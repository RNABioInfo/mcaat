#include "cas/cassette_finder.h"

#include <algorithm>
#include <iostream>

namespace mcaat {

namespace {

// Reasons why a walk ends before a limit is reached.
constexpr char kNoNextGene[] = "NO_NEXT_GENE";
constexpr char kGapFail[] = "GAP_FAIL";

}  // namespace

CasCassette CassetteFinder::DetectCassette(uint64_t repeat_node, SearchDirection direction) const {
    std::cout << __func__ << "\n";
    Walk walk;
    walk.cassette.repeat_node = repeat_node;
    walk.cassette.direction = direction;

    FirstGeneResult first = gene_finder_.FindFirstGene(repeat_node, direction);
    const double length_factor =
        gene_finder_.IsAccepted(first.gene) ? ScoreLength(first.gene, "Gene1", "rejected") : 0.0;
    if (length_factor == 0.0) {
        walk.cassette.stop_reason_code = kNoNextGene;
        return walk.cassette;
    }
    first.gene.normalized_score *= length_factor;
    walk.candidate_types = FindCandidateTypes(first.source_profile_index);
    walk.AddGene(first.gene);

    for (int i = 0; i < context_.search_options.max_genes &&
                    walk.cassette.total_distance_bp < context_.search_options.max_cassette_bp;
         ++i) {
        const WalkStep step = FindNextGene(walk, i);
        walk.cassette.stop_reason_code = step.stop_reason;
        if (!step.stop_reason.empty()) break;
        walk.AddGene(step.gene);
        walk.candidate_types = NarrowTypes(walk);
        walk.cassette.detected_type = DetermineType(walk);
    }
    return Finish(walk);
}

void CassetteFinder::Walk::AddGene(const DetectedCasGene& gene) {
    cassette.genes.push_back(gene);
    cassette.total_distance_bp = gene.distance_from_repeat + gene.gene_length;
    detected_families.insert(gene.gene_family);
}

/// Indices of the types that the first gene can indicate.
std::vector<size_t> CassetteFinder::FindCandidateTypes(size_t profile_index) const {
    std::cout << "  DEBUG: original_profile_index=" << profile_index
              << " profile=" << context_.library.Sizes()[profile_index].filename << std::endl;
    const auto types = context_.classifier.FirstGeneTypes().find(profile_index);
    if (types == context_.classifier.FirstGeneTypes().end()) {
        std::cout << "  DEBUG: NO types found in first_gene_to_types_ for profile index "
                  << profile_index << std::endl;
        return {};
    }

    std::cout << "  DEBUG: Found " << types->second.size() << " types for this profile: ";
    const std::vector<CasTypeRule>& rules = context_.classifier.Rules();
    std::vector<size_t> candidates;
    for (const std::string& type : types->second) {
        std::cout << type << " ";
        const auto rule = std::find_if(rules.begin(), rules.end(),
                                       [&](const CasTypeRule& r) { return r.type_class == type; });
        candidates.push_back(static_cast<size_t>(rule - rules.begin()));
    }
    std::cout << std::endl;
    return candidates;
}

/// Finds the next gene and checks its score, its length and the gap to the previous gene.
CassetteFinder::WalkStep CassetteFinder::FindNextGene(const Walk& walk, int iteration) const {
    DetectedCasGene gene = SearchNextGene(walk, iteration);
    if (!gene_finder_.IsAccepted(gene)) {
        std::cout << "  DEBUG: No gene found (is_complete=" << gene.is_complete
                  << " score=" << gene.normalized_score << ")" << std::endl;
        return {gene, kNoNextGene};
    }
    const double length_factor = ScoreLength(gene, "Gene", "skipped (cassette continues)");
    if (length_factor == 0.0) return {gene, kNoNextGene};
    gene.normalized_score *= length_factor;
    if (!HasPlausibleGap(walk.cassette.genes.back(), gene, walk.cassette.direction)) {
        return {gene, kGapFail};
    }
    return {gene, ""};
}

/// Searches the families of the candidate types first, then all others.
DetectedCasGene CassetteFinder::SearchNextGene(const Walk& walk, int iteration) const {
    const DetectedCasGene& previous = walk.cassette.genes.back();
    const SearchOrigin origin{previous, walk.cassette.direction};
    const std::set<std::string> expected_families = CollectExpectedFamilies(walk);
    const bool skip_guided = expected_families.empty();
    std::cout << "  DEBUG iter " << iteration << ": prev_gene=" << previous.gene_family
              << " dist=" << previous.distance_from_repeat << " len=" << previous.gene_length
              << " | candidate_types=" << walk.candidate_types.size()
              << " expected_families=" << expected_families.size() << " skip_phase1=" << skip_guided
              << std::endl;

    const DetectedCasGene guided = gene_finder_.FindGuided(origin, expected_families);
    const bool allow_exploratory = context_.options.allow_exploratory;
    if (!skip_guided && (!allow_exploratory || gene_finder_.IsAccepted(guided))) return guided;

    std::cout << "  DEBUG: Entering Phase 2 (skip_phase1=" << skip_guided
              << " allow_exploratory=" << allow_exploratory << ")" << std::endl;
    const DetectedCasGene exploratory =
        gene_finder_.FindExploratory(origin, walk.detected_families);
    return exploratory.normalized_score > guided.normalized_score ? exploratory : guided;
}

/// Families of the candidate types that the cassette does not contain yet.
std::set<std::string> CassetteFinder::CollectExpectedFamilies(const Walk& walk) const {
    std::set<std::string> expected;
    for (const size_t type : walk.candidate_types) {
        for (const std::string& family : context_.classifier.Rules()[type].AllFamilies()) {
            if (walk.detected_families.count(family) == 0) expected.insert(family);
        }
    }
    return expected;
}

/// Factor for the score of a gene whose protein has an unusual length, 0 for an impossible one.
/// Near misses stay, because the banded alignment often cuts long multi-domain proteins short.
double CassetteFinder::ScoreLength(const DetectedCasGene& gene, const std::string& label,
                                   const std::string& consequence) const {
    const int length = static_cast<int>(gene.amino_acids.size());
    const double factor = context_.library.AaLengthPenalty(gene.profile_index, length);
    if (factor == 0.0) {
        const ProfileSize& size = context_.library.Sizes()[gene.profile_index];
        std::cout << "  WARNING: " << label << " " << gene.gene_family << " AA length " << length
                  << " wildly outside profile bounds [" << size.min_aa << "," << size.max_aa
                  << "] - " << consequence << std::endl;
    }
    return factor;
}

/// True if the gap between two genes is possible in an operon.
bool CassetteFinder::HasPlausibleGap(const DetectedCasGene& previous, const DetectedCasGene& next,
                                     SearchDirection direction) const {
    const int min_gap = context_.search_options.intergenic_min_bp;
    const int max_gap = context_.search_options.intergenic_max_bp;
    // Between the two start codons lies the gene that is nearer to the start of the operon.
    const int delta = next.distance_from_repeat - previous.distance_from_repeat;
    const int gap =
        delta - (direction == SearchDirection::kUpstream ? next.gene_length : previous.gene_length);
    if (gap >= min_gap && gap <= max_gap) return true;
    std::cout << "  DEBUG: Gap out of range! delta=" << delta << " actual_gap=" << gap
              << " allowed=[" << min_gap << "," << max_gap << "]" << std::endl;
    return false;
}

/// The candidate types that fit the newest gene. Keeps all if none does, so that one
/// unexpected gene does not end the guided search.
std::vector<size_t> CassetteFinder::NarrowTypes(const Walk& walk) const {
    const std::string& family = walk.cassette.genes.back().gene_family;
    const std::vector<size_t> narrowed =
        context_.classifier.NarrowCandidateTypesByFamily(walk.candidate_types, family);
    return narrowed.empty() ? walk.candidate_types : narrowed;
}

/// The type of the unfinished cassette: known once one candidate is left and its rule is met.
std::string CassetteFinder::DetermineType(const Walk& walk) const {
    const std::string& current = walk.cassette.detected_type;
    if (walk.candidate_types.empty()) return current.empty() ? kUnknownType : current;
    const size_t type = walk.candidate_types.front();
    const bool is_decided = walk.candidate_types.size() == 1 &&
                            context_.classifier.IsRuleSatisfied(type, walk.detected_families);
    return is_decided ? context_.classifier.Rules()[type].type_class : current;
}

CasCassette CassetteFinder::Finish(const Walk& walk) const {
    CasCassette cassette = walk.cassette;
    if (cassette.detected_type.empty()) {
        cassette.detected_type = context_.classifier.ClassifyCassette(
            cassette.genes, walk.candidate_types, walk.detected_families);
    }
    const bool reached_limit =
        cassette.total_distance_bp >= context_.search_options.max_cassette_bp;
    const bool all_genes_taken = cassette.genes.size() > 1 && cassette.stop_reason_code.empty();
    if (reached_limit || all_genes_taken) cassette.stop_reason_code = kLimitReached;
    if (cassette.direction == SearchDirection::kUpstream) {
        std::reverse(cassette.genes.begin(), cassette.genes.end());
    }
    return cassette;
}

}  // namespace mcaat
