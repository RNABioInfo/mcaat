#ifndef MCAAT_CAS_GENE_FINDER_H_
#define MCAAT_CAS_GENE_FINDER_H_

#include <cstddef>
#include <cstdint>
#include <set>
#include <string>
#include <vector>

#include "sdbg/sdbg.h"

#include "cas/cas_types.h"
#include "cas/gene_scorer.h"
#include "cas/profile_library.h"
#include "cas/start_codon_finder.h"
#include "cas/type_classifier.h"

namespace mcaat {

/// What all steps of a cassette search share. Holds references: the owner must outlive it.
struct CasSearchContext {
    const SDBG& sdbg;                        ///< graph of the run
    const ProfileLibrary& library;           ///< HMM profiles
    const TypeClassifier& classifier;        ///< subtype rules
    const CasWorkflowOptions& options;       ///< parameters that the user can set
    const CasSearchOptions& search_options;  ///< limits of the search
    const std::vector<bool>& blocked_nodes;  ///< see StartCodonFinder
};

/// The first gene next to an array, and the profile that found it.
struct FirstGeneResult {
    DetectedCasGene gene;                    ///< default gene when none was found
    size_t source_profile_index = SIZE_MAX;  ///< profile that found it, before RefineFamily()
};

/// The gene from which the search goes on, and the side of the array.
struct SearchOrigin {
    const DetectedCasGene& previous;  ///< last gene that was found
    SearchDirection direction;        ///< side of the array
};

/// Finds one Cas gene: the first one of a cassette, or the next one after a known gene.
class GeneFinder {
  public:
    /// Keeps the references of the context.
    explicit GeneFinder(const CasSearchContext& context)
        : context_(context),
          start_codons_(context.sdbg, context.blocked_nodes),
          scorer_(context.sdbg, context.library, context.options) {}

    /// Searches the first-gene profiles over a wide distance range from the array.
    FirstGeneResult FindFirstGene(uint64_t repeat_node, SearchDirection direction) const;

    /// Searches for a gene of the given families after a known gene.
    DetectedCasGene FindGuided(const SearchOrigin& origin,
                               const std::set<std::string>& expected_families) const;

    /// Searches for a gene of any family not detected yet after a known gene.
    DetectedCasGene FindExploratory(const SearchOrigin& origin,
                                    const std::set<std::string>& detected_families) const;

    /// True if the score of a gene is high enough. The default gene never passes.
    bool IsAccepted(const DetectedCasGene& gene) const;

  private:
    enum class SearchPhase { kFirstGene, kGuided, kExploratory };

    /// Inclusive range of distances in bp.
    struct DistanceRange {
        int min;
        int max;
    };

    static std::vector<StartCodonCandidate> SelectByDistance(
        const std::vector<StartCodonCandidate>& sorted_candidates, DistanceRange range,
        int max_count);

    std::vector<DetectedCasGene> ScoreRepresentatives(uint64_t repeat_node,
                                                      SearchDirection direction) const;
    std::vector<DetectedCasGene> SelectHypotheses(const std::vector<DetectedCasGene>& hits) const;
    std::vector<size_t> SelectVariants(const std::vector<size_t>& family_profiles,
                                       const DetectedCasGene& gene) const;
    DetectedCasGene RefineFamily(const DetectedCasGene& gene, SearchDirection direction) const;

    DistanceRange ComputeDistanceRange(const SearchOrigin& origin, const ProfileSize& size) const;
    DistanceRange ComputeWidestRange(const SearchOrigin& origin,
                                     const std::vector<FamilyProfile>& profiles) const;
    std::vector<StartCodonCandidate> FindCandidates(const SearchOrigin& origin,
                                                    const std::vector<FamilyProfile>& profiles,
                                                    SearchPhase phase) const;
    DetectedCasGene SearchProfiles(const SearchOrigin& origin,
                                   const std::vector<FamilyProfile>& profiles,
                                   SearchPhase phase) const;
    DetectedCasGene ScoreCandidate(const SearchOrigin& origin, const StartCodonCandidate& candidate,
                                   const FamilyProfile& profile, SearchPhase phase) const;
    bool PassesPrefilter(const StartCodonCandidate& candidate, size_t profile_index) const;
    bool ReachesScore(const DetectedCasGene& gene, double partial_threshold) const;

    CasSearchContext context_;
    StartCodonFinder start_codons_;
    GeneScorer scorer_;
};

}  // namespace mcaat

#endif  // MCAAT_CAS_GENE_FINDER_H_
