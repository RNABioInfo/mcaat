#ifndef MCAAT_CAS_CASSETTE_FINDER_H_
#define MCAAT_CAS_CASSETTE_FINDER_H_

#include <cstddef>
#include <cstdint>
#include <set>
#include <string>
#include <vector>

#include "cas/cas_types.h"
#include "cas/gene_finder.h"

namespace mcaat {

/// Walks away from an array gene by gene and collects one Cas cassette.
class CassetteFinder {
  public:
    /// Keeps the references of the context.
    explicit CassetteFinder(const CasSearchContext& context)
        : context_(context), gene_finder_(context) {}

    /// Collects the genes on one side of the array. The genes are in the order of the operon:
    /// upstream of the array, the farthest gene comes first.
    CasCassette DetectCassette(uint64_t repeat_node, SearchDirection direction) const;

  private:
    /// A cassette while it grows. The genes are in the order in which they were found.
    struct Walk {
        CasCassette cassette;
        std::set<std::string> detected_families;
        std::vector<size_t> candidate_types;  ///< indices into TypeClassifier::Rules()

        void AddGene(const DetectedCasGene& gene);
    };

    /// A gene to add to the cassette, or the reason why the walk ends.
    struct WalkStep {
        DetectedCasGene gene;
        std::string stop_reason;
    };

    std::vector<size_t> FindCandidateTypes(size_t profile_index) const;
    WalkStep FindNextGene(const Walk& walk, int iteration) const;
    DetectedCasGene SearchNextGene(const Walk& walk, int iteration) const;
    std::set<std::string> CollectExpectedFamilies(const Walk& walk) const;
    double ScoreLength(const DetectedCasGene& gene, const std::string& label,
                       const std::string& consequence) const;
    bool HasPlausibleGap(const DetectedCasGene& previous, const DetectedCasGene& next,
                         SearchDirection direction) const;
    std::vector<size_t> NarrowTypes(const Walk& walk) const;
    std::string DetermineType(const Walk& walk) const;
    CasCassette Finish(const Walk& walk) const;

    CasSearchContext context_;
    GeneFinder gene_finder_;
};

}  // namespace mcaat

#endif  // MCAAT_CAS_CASSETTE_FINDER_H_
