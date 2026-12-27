#include "cas/type_classifier.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iostream>
#include <optional>
#include <stdexcept>

#include "config/text.h"

namespace mcaat {

namespace {

/// Families that are part of many types: adaptation genes and regulatory accessory genes.
const std::set<std::string> kMultiModelFamilies = {"cas1",  "cas2",    "cas3", "cas4", "cas6",
                                                   "cas6e", "cas6f",   "rt",   "wyl",  "deddh",
                                                   "casr",  "primpol", "pd"};

// Weights of the final score of a type. Mandatory genes decide. The subtype names in the profile
// names are the only difference between types with the same families, such as III-A and III-D.
// The number of known instances favours common types.
constexpr double kMandatoryWeight = 1000.0;
constexpr double kSubtypeTagWeight = 100.0;
constexpr double kPrevalenceWeight = 50.0;
constexpr double kGeneWeight = 10.0;

/// Columns of the rules file.
enum RuleColumn : size_t { kTypeColumn, kMandatoryColumn, kAccessoryColumn, kFirstNumberColumn };

/// Order of the numbers after the gene columns. The maximum number of genes is not used.
enum RuleNumber : size_t { kMinMandatory, kMinGenes, kMaxGenes, kKnownInstances };

/// Families of a gene entry. '|' separates alternatives.
CasTypeRule::FamilySlot ParseFamilySlot(const std::string& entry) {
    CasTypeRule::FamilySlot slot;
    for (const std::string& gene : Split(entry, '|')) {
        if (!gene.empty()) slot.insert(ExtractGeneFamily(gene));
    }
    return slot;
}

std::vector<CasTypeRule::FamilySlot> ParseFamilySlots(const std::string& column) {
    std::vector<CasTypeRule::FamilySlot> slots;
    for (const std::string& entry : Split(column, ';')) {
        if (!entry.empty()) slots.push_back(ParseFamilySlot(entry));
    }
    return slots;
}

/// The numbers at the end of a rule. A column that is not a number is left out.
std::vector<int> ParseNumbers(const std::vector<std::string>& columns) {
    std::vector<int> numbers;
    for (size_t i = kFirstNumberColumn; i < columns.size(); ++i) {
        try {
            numbers.push_back(std::stoi(columns[i]));
        } catch (const std::logic_error&) {
            continue;
        }
    }
    return numbers;
}

/// Parses one line of the rules file. Comments, the header and rules without genes give nothing.
std::optional<CasTypeRule> ParseRule(const std::string& line) {
    const bool is_header =
        line.find("type_class") != std::string::npos && line.find("mandatory") != std::string::npos;
    if (line.empty() || line[0] == '#' || is_header) return std::nullopt;

    std::vector<std::string> columns = Split(line, ',');
    columns.resize(std::max<size_t>(columns.size(), kFirstNumberColumn));
    CasTypeRule rule;
    rule.type_class = columns[kTypeColumn];
    rule.mandatory_families = ParseFamilySlots(columns[kMandatoryColumn]);
    rule.accessory_families = ParseFamilySlots(columns[kAccessoryColumn]);
    if (rule.mandatory_families.empty() && rule.accessory_families.empty()) return std::nullopt;

    const std::vector<int> numbers = ParseNumbers(columns);
    if (numbers.size() > kMinMandatory) rule.min_mandatory = numbers[kMinMandatory];
    if (numbers.size() > kMinGenes) rule.min_genes = numbers[kMinGenes];
    if (numbers.size() > kKnownInstances) rule.db_count = std::max(1, numbers[kKnownInstances]);
    return rule;
}

}  // namespace

TypeClassifier::TypeClassifier(const ProfileLibrary& library, const std::string& rules_csv_path)
    : library_(library) {
    LoadRulesFromCsv(rules_csv_path);
    BuildFirstGeneIndex();
}

std::string TypeClassifier::ClassifyCassette(const std::vector<DetectedCasGene>& genes,
                                             const std::vector<size_t>& candidate_type_indices,
                                             const std::set<std::string>& detected_families) const {
    const std::vector<size_t> candidates = candidate_type_indices.empty()
                                               ? FindCandidateTypes(detected_families)
                                               : candidate_type_indices;
    std::string best_type = kUnknownType;
    double best_score = -1.0;
    for (const size_t index : candidates) {
        if (!IsRuleSatisfied(index, detected_families)) continue;
        const CasTypeRule& rule = type_rules_[index];
        const double score = rule.CountMatchedMandatory(detected_families) * kMandatoryWeight +
                             ScoreSubtypeTags(genes, rule.type_class) +
                             rule.CountMatchedTotal(detected_families) * kGeneWeight +
                             kPrevalenceWeight * std::log(static_cast<double>(rule.db_count) + 1.0);
        if (score > best_score) {
            best_score = score;
            best_type = rule.type_class;
        }
    }
    return best_type;
}

bool TypeClassifier::IsRuleSatisfied(size_t type_index,
                                     const std::set<std::string>& detected_families) const {
    const CasTypeRule& rule = type_rules_[type_index];
    return rule.CountMatchedMandatory(detected_families) >= rule.min_mandatory &&
           rule.CountMatchedTotal(detected_families) >= rule.min_genes;
}

std::vector<size_t> TypeClassifier::NarrowCandidateTypesByFamily(
    const std::vector<size_t>& candidate_type_indices, const std::string& detected_family) const {
    if (kMultiModelFamilies.count(detected_family) > 0) return candidate_type_indices;
    std::vector<size_t> remaining;
    for (const size_t index : candidate_type_indices) {
        if (type_rules_[index].MatchesFamily(detected_family)) remaining.push_back(index);
    }
    return remaining;
}

void TypeClassifier::LoadRulesFromCsv(const std::string& rules_csv_path) {
    std::cout << "Loading the Cas type rules\n";
    std::ifstream in(rules_csv_path);
    if (!in) {
        std::cerr << "Warning: Could not open rules file: " << rules_csv_path << "\n";
        return;
    }
    std::string line;
    while (std::getline(in, line)) {
        const std::optional<CasTypeRule> rule = ParseRule(line);
        if (rule) type_rules_.push_back(*rule);
    }
}

void TypeClassifier::BuildFirstGeneIndex() {
    std::cout << __func__ << "\n";
    std::set<std::string> families;
    std::set<size_t> first_gene_set;
    for (const CasTypeRule& rule : type_rules_) {
        for (const std::string& family : rule.AllFamilies()) {
            const auto found = library_.Families().find(family);
            if (found == library_.Families().end()) continue;
            families.insert(family);
            first_gene_set.insert(found->second.begin(), found->second.end());
            // A family that most types share says nothing about the type of the cassette.
            if (kMultiModelFamilies.count(family) == 0) {
                AddFirstGeneType(found->second, rule.type_class);
            }
        }
    }
    first_gene_profile_indices_.assign(first_gene_set.begin(), first_gene_set.end());

    if (first_gene_profile_indices_.empty()) {
        std::cerr << "Error: No profile matches the rules file. No Cas genes can be found.\n";
    }
    first_gene_representatives_ = library_.SelectLongestProfiles(families);
    std::cout << "  first-gene representatives: " << first_gene_representatives_.size()
              << " families (" << first_gene_profile_indices_.size() << " profiles)\n";
}

void TypeClassifier::AddFirstGeneType(const std::vector<size_t>& profile_indices,
                                      const std::string& type_class) {
    for (const size_t index : profile_indices) {
        std::vector<std::string>& types = first_gene_to_types_[index];
        if (std::find(types.begin(), types.end(), type_class) == types.end()) {
            types.push_back(type_class);
        }
    }
}

std::vector<size_t> TypeClassifier::FindCandidateTypes(
    const std::set<std::string>& detected_families) const {
    std::vector<size_t> candidates;
    for (size_t i = 0; i < type_rules_.size(); ++i) {
        if (type_rules_[i].CountMatchedMandatory(detected_families) > 0) candidates.push_back(i);
    }
    return candidates;
}

/// Bonus for the genes whose profile name contains the type.
double TypeClassifier::ScoreSubtypeTags(const std::vector<DetectedCasGene>& genes,
                                        const std::string& type_class) const {
    double bonus = 0.0;
    for (const DetectedCasGene& gene : genes) {
        if (gene.profile_index >= library_.Sizes().size()) continue;
        const std::string& profile_name = library_.Sizes()[gene.profile_index].filename;
        if (ExtractSubtypeTags(profile_name).count(type_class) > 0) {
            bonus += kSubtypeTagWeight * std::max(0.0, gene.normalized_score);
        }
    }
    return bonus;
}

}  // namespace mcaat
