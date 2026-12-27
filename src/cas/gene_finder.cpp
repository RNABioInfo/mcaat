#include "cas/gene_finder.h"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <iostream>
#include <iterator>
#include <limits>
#include <map>
#include <mutex>

namespace mcaat {

namespace {

// The first genes to refine. The limit per family keeps the common adaptation genes from
// crowding out the signature genes, which decide the type.
constexpr size_t kMaxHypotheses = 20;
constexpr size_t kMaxHypothesesPerFamily = 3;

// A variant of a family is tried if the gene is at most 30% outside its length limits.
constexpr double kShortestVariantRatio = 0.7;
constexpr double kLongestVariantRatio = 1.3;

/// Shorter profiles skip the prefilter: the start of the protein may carry no signal.
constexpr int kMinPrefilterLength = 200;

/// Lowest normalized score of an incomplete gene in the exploratory search.
constexpr double kExploratoryPartialScore = 0.5;

/// The best gene that the threads of a search have found so far. If two genes have the same
/// score, the first one stays, so the result can depend on the timing of the threads.
class BestGene {
  public:
    explicit BestGene(double high_confidence) : high_confidence_(high_confidence) {}

    /// True once a gene is so good that the search can stop.
    bool IsFinal() const { return is_final_.load(std::memory_order_relaxed); }

    /// Keeps the gene if it is better than the best one so far. Safe to call from all threads.
    void Offer(const DetectedCasGene& gene) {
        const std::lock_guard<std::mutex> lock(mutex_);
        if (gene.normalized_score <= gene_.normalized_score) return;
        gene_ = gene;
        if (gene.normalized_score >= high_confidence_) {
            is_final_.store(true, std::memory_order_relaxed);
        }
    }

    /// Only for use after the parallel search.
    const DetectedCasGene& Gene() const { return gene_; }

  private:
    const double high_confidence_;
    std::atomic<bool> is_final_{false};
    std::mutex mutex_;
    DetectedCasGene gene_;
};

void SortByDistance(std::vector<StartCodonCandidate>& candidates) {
    std::sort(candidates.begin(), candidates.end(),
              [](const StartCodonCandidate& a, const StartCodonCandidate& b) {
                  return a.distance < b.distance;
              });
}

}  // namespace

FirstGeneResult GeneFinder::FindFirstGene(uint64_t repeat_node, SearchDirection direction) const {
    std::cout << " (" << context_.classifier.FirstGeneRepresentatives().size()
              << " first-gene reps, " << context_.classifier.FirstGeneProfiles().size()
              << " profiles)..." << std::flush;
    const std::vector<DetectedCasGene> hypotheses =
        SelectHypotheses(ScoreRepresentatives(repeat_node, direction));
    std::cout << "  DEBUG: first-gene hypotheses after scoring=" << hypotheses.size() << std::endl;

    FirstGeneResult best;
    for (const DetectedCasGene& hypothesis : hypotheses) {
        const DetectedCasGene refined = RefineFamily(hypothesis, direction);
        if (!best.gene.is_complete || refined.normalized_score > best.gene.normalized_score) {
            best = {refined, hypothesis.profile_index};
        }
    }
    return best;
}

DetectedCasGene GeneFinder::FindGuided(const SearchOrigin& origin,
                                       const std::set<std::string>& expected_families) const {
    const std::vector<FamilyProfile> profiles =
        context_.library.SelectLongestProfiles(expected_families);
    DetectedCasGene best;
    if (!profiles.empty()) best = SearchProfiles(origin, profiles, SearchPhase::kGuided);
    std::cout << "  DEBUG Phase1 result: best_gene.is_complete=" << best.is_complete
              << " score=" << best.normalized_score << std::endl;
    return IsAccepted(best) ? RefineFamily(best, origin.direction) : best;
}

DetectedCasGene GeneFinder::FindExploratory(const SearchOrigin& origin,
                                            const std::set<std::string>& detected_families) const {
    std::vector<FamilyProfile> profiles;
    for (const auto& [family, indices] : context_.library.Families()) {
        if (detected_families.count(family) > 0) continue;
        for (const size_t index : indices) {
            profiles.push_back({index, family});
        }
    }
    return SearchProfiles(origin, profiles, SearchPhase::kExploratory);
}

bool GeneFinder::IsAccepted(const DetectedCasGene& gene) const {
    return ReachesScore(gene, context_.library.PartialScoreThreshold(gene.profile_index));
}

/// The nearest candidate of each equal slice of the range, at most max_count.
std::vector<StartCodonCandidate> GeneFinder::SelectByDistance(
    const std::vector<StartCodonCandidate>& sorted_candidates, DistanceRange range, int max_count) {
    std::vector<StartCodonCandidate> selected;
    const int span = range.max - range.min + 1;
    const int bin_width = std::max(1, (span + max_count - 1) / max_count);
    const auto first = std::lower_bound(
        sorted_candidates.begin(), sorted_candidates.end(), range.min,
        [](const StartCodonCandidate& candidate, int min) { return candidate.distance < min; });
    int last_bin = -1;
    for (auto it = first; it != sorted_candidates.end() && it->distance <= range.max; ++it) {
        const int bin = (it->distance - range.min) / bin_width;
        if (bin == last_bin) continue;
        selected.push_back(*it);
        last_bin = bin;
    }
    return selected;
}

/// The best gene of each first-gene family. The distance of the first gene from the array does
/// not depend on its length, so every profile sees the same candidates.
std::vector<DetectedCasGene> GeneFinder::ScoreRepresentatives(uint64_t repeat_node,
                                                              SearchDirection direction) const {
    const CasSearchOptions& search_options = context_.search_options;
    const DistanceRange range{context_.options.first_gene_min_distance,
                              search_options.first_gene_search_max_bp};
    std::vector<StartCodonCandidate> candidates = start_codons_.FindStartCodonCandidates(
        repeat_node, range.min, range.max, search_options.bfs_max_candidates, direction);
    SortByDistance(candidates);
    candidates = SelectByDistance(candidates, range, search_options.first_gene_bins);

    const DetectedCasGene array_end;
    const SearchOrigin origin{array_end, direction};
    const std::vector<FamilyProfile>& representatives =
        context_.classifier.FirstGeneRepresentatives();
    std::vector<DetectedCasGene> best_genes(representatives.size());
    // Graph, profiles and candidates are only read here. Each iteration writes its own slot, and
    // the score cache of GeneScorer is thread_local.
#pragma omp parallel for schedule(dynamic)
    for (size_t i = 0; i < representatives.size(); ++i) {
        for (const StartCodonCandidate& candidate : candidates) {
            const DetectedCasGene gene =
                ScoreCandidate(origin, candidate, representatives[i], SearchPhase::kFirstGene);
            if (gene.normalized_score > best_genes[i].normalized_score) best_genes[i] = gene;
        }
    }
    return best_genes;
}

/// The accepted genes with the best scores, limited per family and in total.
std::vector<DetectedCasGene> GeneFinder::SelectHypotheses(
    const std::vector<DetectedCasGene>& hits) const {
    std::vector<DetectedCasGene> accepted;
    std::copy_if(hits.begin(), hits.end(), std::back_inserter(accepted),
                 [this](const DetectedCasGene& hit) { return IsAccepted(hit); });
    std::sort(accepted.begin(), accepted.end(),
              [](const DetectedCasGene& a, const DetectedCasGene& b) {
                  return a.normalized_score > b.normalized_score;
              });

    std::vector<DetectedCasGene> selected;
    std::map<std::string, size_t> family_counts;
    for (const DetectedCasGene& gene : accepted) {
        if (selected.size() >= kMaxHypotheses) break;
        if (++family_counts[gene.gene_family] <= kMaxHypothesesPerFamily) selected.push_back(gene);
    }
    return selected;
}

/// Profiles of a family that fit the length of the gene. Always contains the gene's own profile.
std::vector<size_t> GeneFinder::SelectVariants(const std::vector<size_t>& family_profiles,
                                               const DetectedCasGene& gene) const {
    std::vector<size_t> variants;
    for (const size_t index : family_profiles) {
        const ProfileSize& size = context_.library.Sizes()[index];
        const int shortest = static_cast<int>(size.min_bp * kShortestVariantRatio);
        const int longest = static_cast<int>(size.max_bp * kLongestVariantRatio);
        if (gene.gene_length >= shortest && gene.gene_length <= longest) variants.push_back(index);
    }
    if (std::find(variants.begin(), variants.end(), gene.profile_index) == variants.end()) {
        variants.push_back(gene.profile_index);
    }
    return variants;
}

/// Scores the gene with the other profiles of its family and returns the best result.
DetectedCasGene GeneFinder::RefineFamily(const DetectedCasGene& gene,
                                         SearchDirection direction) const {
    const auto family = context_.library.Families().find(gene.gene_family);
    if (family == context_.library.Families().end() || family->second.size() < 2) return gene;

    const std::vector<size_t> variants = SelectVariants(family->second, gene);
    const int start_offset = std::max(0, start_codons_.FindStartCodonOffset(gene.start_node));
    std::vector<DetectedCasGene> results(variants.size());
    // Graph, profiles and variants are only read here. Each iteration writes its own slot, and
    // the score cache of GeneScorer is thread_local.
#pragma omp parallel for schedule(dynamic)
    for (size_t i = 0; i < variants.size(); ++i) {
        results[i] = scorer_.ScoreStartNodeWithProfile(gene.start_node, gene.distance_from_repeat,
                                                       start_offset, variants[i], direction);
    }

    DetectedCasGene best = gene;
    for (const DetectedCasGene& result : results) {
        // A complete gene needs no minimum here: it has to beat one that was accepted.
        const bool is_usable = result.is_complete || IsAccepted(result);
        if (!is_usable || result.normalized_score <= best.normalized_score) continue;
        best = result;
        best.gene_family = gene.gene_family;
    }
    return best;
}

/// Distances from the start of the previous gene to the start of the next one. Upstream, the
/// next gene and the gap lie in between; downstream, the previous gene and the gap.
GeneFinder::DistanceRange GeneFinder::ComputeDistanceRange(const SearchOrigin& origin,
                                                           const ProfileSize& size) const {
    const bool upstream = origin.direction == SearchDirection::kUpstream;
    const int shortest_gene = upstream ? size.min_bp : origin.previous.gene_length;
    const int longest_gene = upstream ? size.max_bp : origin.previous.gene_length;
    return {shortest_gene + context_.search_options.intergenic_min_bp,
            longest_gene + context_.search_options.intergenic_max_bp};
}

/// The range that contains the ranges of all profiles.
GeneFinder::DistanceRange GeneFinder::ComputeWidestRange(
    const SearchOrigin& origin, const std::vector<FamilyProfile>& profiles) const {
    // Downstream, the range does not depend on the profile.
    if (origin.direction == SearchDirection::kDownstream) return ComputeDistanceRange(origin, {});
    DistanceRange widest{std::numeric_limits<int>::max(), 0};
    for (const FamilyProfile& profile : profiles) {
        const DistanceRange range =
            ComputeDistanceRange(origin, context_.library.Sizes()[profile.profile_index]);
        widest.min = std::min(widest.min, range.min);
        widest.max = std::max(widest.max, range.max);
    }
    return widest;
}

/// One graph traversal for all profiles. Returns the candidates in order of their distance.
std::vector<StartCodonCandidate> GeneFinder::FindCandidates(
    const SearchOrigin& origin, const std::vector<FamilyProfile>& profiles,
    SearchPhase phase) const {
    const DistanceRange range = ComputeWidestRange(origin, profiles);
    std::vector<StartCodonCandidate> candidates = start_codons_.FindStartCodonCandidatesFromNode(
        origin.previous.start_node, range.min, range.max,
        context_.search_options.bfs_max_candidates, origin.direction);
    std::cout << "  DEBUG Phase" << (phase == SearchPhase::kGuided ? 1 : 2)
              << ": profiles=" << profiles.size() << " search_range=[" << range.min << ","
              << range.max << "] BFS found " << candidates.size() << " candidates" << std::endl;
    SortByDistance(candidates);
    return candidates;
}

/// The best gene of all profiles, or the default gene.
DetectedCasGene GeneFinder::SearchProfiles(const SearchOrigin& origin,
                                           const std::vector<FamilyProfile>& profiles,
                                           SearchPhase phase) const {
    const CasSearchOptions& search_options = context_.search_options;
    const std::vector<StartCodonCandidate> candidates = FindCandidates(origin, profiles, phase);
    BestGene best(phase == SearchPhase::kGuided ? search_options.phase1_high_confidence
                                                : search_options.phase2_high_confidence);
    // Graph, profiles and candidates are only read here. BestGene locks its own data, and the
    // score cache of GeneScorer is thread_local.
#pragma omp parallel for schedule(dynamic)
    for (size_t i = 0; i < profiles.size(); ++i) {
        if (best.IsFinal()) continue;
        const DistanceRange range =
            ComputeDistanceRange(origin, context_.library.Sizes()[profiles[i].profile_index]);
        for (const StartCodonCandidate& candidate :
             SelectByDistance(candidates, range, search_options.profile_window_count)) {
            if (best.IsFinal()) break;
            best.Offer(ScoreCandidate(origin, candidate, profiles[i], phase));
        }
    }
    return best.Gene();
}

/// Scores one start codon with one profile. Returns the default gene if the score is too low for
/// the phase.
DetectedCasGene GeneFinder::ScoreCandidate(const SearchOrigin& origin,
                                           const StartCodonCandidate& candidate,
                                           const FamilyProfile& profile, SearchPhase phase) const {
    const size_t index = profile.profile_index;
    if (phase == SearchPhase::kGuided && !PassesPrefilter(candidate, index)) return {};
    DetectedCasGene gene = scorer_.ScoreStartNodeWithProfile(
        candidate.node, origin.previous.distance_from_repeat + candidate.distance, candidate.offset,
        index, origin.direction);
    const bool is_exploratory = phase == SearchPhase::kExploratory;
    if (is_exploratory ? !ReachesScore(gene, kExploratoryPartialScore) : !IsAccepted(gene)) {
        return {};
    }
    gene.gene_family = profile.family;
    gene.is_putative = is_exploratory;
    return gene;
}

bool GeneFinder::PassesPrefilter(const StartCodonCandidate& candidate, size_t profile_index) const {
    if (context_.library.Sizes()[profile_index].length < kMinPrefilterLength) return true;
    return scorer_.ScoreForPrefilter(candidate.node, candidate.offset, profile_index) >=
           context_.search_options.shallow_threshold;
}

/// True if a complete gene has the minimum score, or an incomplete one the given score.
bool GeneFinder::ReachesScore(const DetectedCasGene& gene, double partial_threshold) const {
    return gene.normalized_score >=
           (gene.is_complete ? context_.options.min_normalized_score : partial_threshold);
}

}  // namespace mcaat
