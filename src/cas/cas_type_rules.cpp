#include "mcaat/cas/cas_workflow.h"
#include "mcaat/cas/cas_gene_detector.h"
#include <algorithm>
#include <atomic>
#include <mutex>
#include <set>
#include <queue>
#include <iostream>
#include <fstream>
#include <sstream>
#include <cstdlib>
#include <cmath>
#include <limits>
#include <omp.h>

// Genes that appear in many types — skip candidate-type narrowing when detected.
// These are adaptation genes (cas1/2/3/4/6) and regulatory accessory genes.
static const std::set<std::string> MULTI_MODEL_FAMILIES = {
    "cas1", "cas2", "cas3", "cas4", "cas6", "cas6e", "cas6f",
    "rt", "wyl", "deddh", "casr", "primpol", "pd"
};

void CasWorkflow::LoadRulesFromCSV(const std::string& rules_csv_path) {
    std::cout << __func__ << "\n";
    std::ifstream file(rules_csv_path);
    if (!file.is_open()) {
        std::cerr << "Warning: Could not open rules file: " << rules_csv_path << "\n";
        return;
    }
    
    std::string line;
    int line_num = 0;
    int skipped = 0;
    int parsed = 0;
    
    while (std::getline(file, line)) {
        ++line_num;
        
        // Skip comments and header
        if (line.empty() || line[0] == '#') {
            skipped++;
            continue;
        }
        // Skip header line
        if (line.find("type_class") != std::string::npos && line.find("mandatory") != std::string::npos) {
            skipped++;
            continue;
        }
        
        CasTypeRule rule;
        
        // CSV format: type_class,"mandatory_profiles","accessory_profiles",min_mandatory,min_genes,max_genes
        // Find first comma (after type_class)
        size_t pos = 0;
        size_t first_comma = line.find(',');
        if (first_comma == std::string::npos) continue;
        
        rule.type_class = line.substr(0, first_comma);
        pos = first_comma + 1;
        
        // Helper lambda to parse a field with semicolon-separated gene names (NO QUOTES)
        // Gene names with | represent alternatives (any one satisfies)
        auto parseField = [&](std::vector<std::string>& genes) {
            size_t next_comma = line.find(',', pos);
            size_t end_pos = (next_comma != std::string::npos) ? next_comma : line.size();
            
            std::string field = line.substr(pos, end_pos - pos);
            if (!field.empty()) {
                std::stringstream ss(field);
                std::string gene;
                while (std::getline(ss, gene, ';')) {
                    if (!gene.empty()) {
                        genes.push_back(gene);
                    }
                }
            }
            pos = (next_comma != std::string::npos) ? next_comma + 1 : line.size();
        };
        
        // Parse mandatory_genes (type-defining mandatory genes)
        parseField(rule.mandatory_genes);
        
        // Parse accessory_genes (optional genes including adaptation)
        parseField(rule.accessory_genes);
        
        // Parse min_mandatory, min_genes, and max_genes
        std::string remaining = line.substr(pos);
        std::stringstream rs(remaining);
        std::string val;
        int idx = 0;
        while (std::getline(rs, val, ',')) {
            try {
                int v = std::stoi(val);
                if (idx == 0) rule.min_mandatory = v;
                else if (idx == 1) rule.min_genes = v;
                else if (idx == 2) rule.max_genes = v;
                else if (idx == 3) rule.db_count  = std::max(1, v);
                ++idx;
            } catch (...) {}
        }
        
        if (!rule.mandatory_genes.empty() || !rule.accessory_genes.empty()) {
            parsed++;
            
            // Extract gene families from profile names for family-based matching
            // Each entry may contain alternatives separated by |
            auto extractFamilies = [](const std::string& gene_entry) -> std::set<std::string> {
                std::set<std::string> families;
                if (gene_entry.find('|') != std::string::npos) {
                    std::stringstream ss(gene_entry);
                    std::string alt;
                    while (std::getline(ss, alt, '|')) {
                        if (!alt.empty()) {
                            families.insert(ExtractGeneFamily(alt));
                        }
                    }
                } else {
                    families.insert(ExtractGeneFamily(gene_entry));
                }
                return families;
            };
            
            for (const auto& gene_entry : rule.mandatory_genes) {
                rule.mandatory_families.push_back(extractFamilies(gene_entry));
            }
            for (const auto& gene_entry : rule.accessory_genes) {
                rule.accessory_families.push_back(extractFamilies(gene_entry));
            }
            type_rules_.push_back(rule);
        }
    }
    
}

void CasWorkflow::BuildFirstGeneIndex() {
    std::cout << __func__ << "\n";
    std::set<size_t> first_gene_set;
    
    // Helper lambda to process gene entries (handles | alternatives)
    auto processGeneEntry = [&](const std::string& gene_entry, const std::string& type_class) {
        std::vector<std::string> alternatives;
        if (gene_entry.find('|') != std::string::npos) {
            std::stringstream ss(gene_entry);
            std::string alt;
            while (std::getline(ss, alt, '|')) {
                if (!alt.empty()) {
                    alternatives.push_back(alt);
                }
            }
        } else {
            alternatives.push_back(gene_entry);
        }
        
        for (const auto& gene_name : alternatives) {
            // Extract FAMILY from the gene name (e.g., "cas3_I" -> "cas3")
            std::string family = ExtractGeneFamily(gene_name);
            auto it = family_to_profiles_.find(family);
            
            if (it != family_to_profiles_.end()) {
                // Ubiquitous adaptation / accessory genes (cas1/2/3/4/6, rt, wyl, ...)
                // belong to nearly every type. Mapping them to every type's candidate
                // list unfocuses Phase 1 (expected_families balloons) and biases the
                // first-detected family to add no real information. Keep them as valid
                // first-gene seeds for BFS but do NOT use them to nominate candidate
                // type indices.
                const bool is_multi_model = MULTI_MODEL_FAMILIES.count(family) > 0;
                for (size_t idx : it->second) {
                    first_gene_set.insert(idx);
                    if (is_multi_model) continue;
                    // Track which types this gene can indicate (avoid duplicates)
                    auto& types = first_gene_to_types_[idx];
                    if (std::find(types.begin(), types.end(), type_class) == types.end()) {
                        types.push_back(type_class);
                    }
                }
            }
        }
    };
    
    for (const auto& rule : type_rules_) {
        // ALL mandatory genes can start a cassette (type-defining from XML)
        for (const auto& gene_entry : rule.mandatory_genes) {
            processGeneEntry(gene_entry, rule.type_class);
        }
        
        // ALL accessory genes can start a cassette (accessory from XML)
        // Includes adaptation genes (cas1/2/4) and other optional genes (cas6, cas3, etc.)
        for (const auto& gene_entry : rule.accessory_genes) {
            processGeneEntry(gene_entry, rule.type_class);
        }
    }
    
    first_gene_profile_indices_.assign(first_gene_set.begin(), first_gene_set.end());
    
    if (first_gene_profile_indices_.empty()) {
        std::cerr << "ERROR: No first-gene profiles loaded! Detection will fail!\n";
    }

    // OPTIMIZATION: Build first-gene REPRESENTATIVES — one (longest) profile per
    // family. Phase 1 first-gene scan iterates these (~80 profiles) instead of
    // all first-gene profiles (~500). The winner is then refined via the
    // family-refinement pass below, so accuracy is preserved.
    {
        std::map<std::string, size_t> best_per_family;  // family -> profile_idx with longest LENG
        for (size_t idx : first_gene_profile_indices_) {
            std::string fam = ExtractGeneFamily(profiles_[idx].filename);
            auto it = best_per_family.find(fam);
            if (it == best_per_family.end() || profiles_[idx].leng > profiles_[it->second].leng) {
                best_per_family[fam] = idx;
            }
        }
        first_gene_representatives_.clear();
        first_gene_representatives_.reserve(best_per_family.size());
        for (const auto& [fam, idx] : best_per_family) {
            first_gene_representatives_.push_back({idx, fam});
        }
        std::cout << "  first-gene representatives: " << first_gene_representatives_.size()
                  << " families (was " << first_gene_profile_indices_.size() << " profiles)\n";
    }
    
    // Pre-load first-gene profiles for fast Phase 1 detection
    for (size_t idx : first_gene_profile_indices_) {
        if (loaded_profiles_[idx].LoadFromFile(profiles_dir_ + "/" + profiles_[idx].filename)) {
            profile_loaded_[idx] = true;
        }
    }
    
    // PRE-LOAD ALL PROFILES to avoid lock contention in parallel loops
    #pragma omp parallel for schedule(dynamic)
    for (size_t idx = 0; idx < profiles_.size(); ++idx) {
        if (!profile_loaded_[idx]) {
            #pragma omp critical(profile_load)
            {
                if (!profile_loaded_[idx]) {
                    loaded_profiles_[idx].LoadFromFile(profiles_dir_ + "/" + profiles_[idx].filename);
                    profile_loaded_[idx] = true;
                }
            }
        }
    }
}

void CasWorkflow::BuildFamilyIndex() {
    family_to_profiles_.clear();
    for (size_t i = 0; i < profiles_.size(); ++i) {
        std::string family = ExtractGeneFamily(profiles_[i].filename);
        family_to_profiles_[family].push_back(i);
    }
}

std::vector<size_t> CasWorkflow::GetProfileIndicesForType(const std::string& type_class) const {
    std::vector<size_t> indices;
    std::set<size_t> seen;
    
    // Find the rule for this type
    for (const auto& rule : type_rules_) {
        if (rule.type_class == type_class) {
            // Helper to resolve a rule family name to all matching profile indices.
            // Rule entries are families (e.g. cas5), not exact profile stems (e.g. cas5_I-E_2).
            auto resolveGene = [&](const std::string& gene_entry) {
                if (gene_entry.find('|') != std::string::npos) {
                    std::stringstream ss(gene_entry);
                    std::string alt;
                    while (std::getline(ss, alt, '|')) {
                        std::string family = ExtractGeneFamily(alt);
                        auto it = family_to_profiles_.find(family);
                        if (it != family_to_profiles_.end()) {
                            for (size_t idx : it->second) {
                                if (seen.insert(idx).second) {
                                    indices.push_back(idx);
                                }
                            }
                        }
                    }
                } else {
                    std::string family = ExtractGeneFamily(gene_entry);
                    auto it = family_to_profiles_.find(family);
                    if (it != family_to_profiles_.end()) {
                        for (size_t idx : it->second) {
                            if (seen.insert(idx).second) {
                                indices.push_back(idx);
                            }
                        }
                    }
                }
            };
            
            // Get all profile indices for genes in this rule
            for (const auto& gene_name : rule.mandatory_genes) {
                resolveGene(gene_name);
            }
            for (const auto& gene_name : rule.accessory_genes) {
                resolveGene(gene_name);
            }
            break;
        }
    }
    
    return indices;
}

// Score how well a set of detected gene families matches a candidate type
// Returns: pair<interference_matches, total_matches>
std::pair<int, int> CasWorkflow::ScoreTypeMatch(
    size_t type_idx, const std::set<std::string>& detected_families) const {
    
    if (type_idx >= type_rules_.size()) return {0, 0};
    const auto& rule = type_rules_[type_idx];
    
    int interf_matches = rule.CountMatchedInterference(detected_families);
    int total_matches = rule.CountMatchedTotal(detected_families);
    
    return {interf_matches, total_matches};
}

// Find all candidate types that could match a set of detected gene families
std::vector<size_t> CasWorkflow::FindCandidateTypes(
    const std::set<std::string>& detected_families) const {
    
    std::vector<size_t> candidates;
    
    for (size_t i = 0; i < type_rules_.size(); ++i) {
        const auto& rule = type_rules_[i];
        int interf_matches = rule.CountMatchedInterference(detected_families);
        
        // Must have at least one interference gene match to be a candidate
        if (interf_matches > 0) {
            candidates.push_back(i);
        }
    }
    
    return candidates;
}

// Narrow candidate types based on a newly detected gene family.
// Multi-model families (cas1/2/3/4/6, regulatory) appear in almost every type,
// so detecting them provides no discriminatory power — skip narrowing for them.
std::vector<size_t> CasWorkflow::NarrowCandidateTypesByFamily(
    const std::vector<size_t>& candidate_type_indices,
    const std::string& detected_family) const {

    // Do not narrow on ubiquitous multi-model genes
    if (MULTI_MODEL_FAMILIES.count(detected_family)) {
        return candidate_type_indices;
    }

    std::vector<size_t> remaining;
    for (size_t type_idx : candidate_type_indices) {
        if (type_idx >= type_rules_.size()) continue;
        const auto& rule = type_rules_[type_idx];
        if (rule.MatchesInterferenceFamily(detected_family) ||
            rule.MatchesAdaptationFamily(detected_family) ||
            rule.MatchesAccessoryFamily(detected_family)) {
            remaining.push_back(type_idx);
        }
    }
    return remaining;
}
