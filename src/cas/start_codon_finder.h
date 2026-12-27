#ifndef MCAAT_CAS_START_CODON_FINDER_H_
#define MCAAT_CAS_START_CODON_FINDER_H_

#include <cstdint>
#include <optional>
#include <set>
#include <vector>

#include "sdbg/sdbg.h"

#include "cas/cas_types.h"

namespace mcaat {

/// Finds start codons with a long enough reading frame around a graph node.
class StartCodonFinder {
  public:
    /// blocked_nodes: nodes of the arrays, which the search never enters. May be empty.
    /// The caller owns the vector and may refill it between searches.
    StartCodonFinder(const SDBG& sdbg, const std::vector<bool>& blocked_nodes)
        : sdbg_(sdbg), blocked_nodes_(blocked_nodes) {}

    /// Searches from the array. Spreads the candidates evenly over the distance range.
    std::vector<StartCodonCandidate> FindStartCodonCandidates(uint64_t repeat_node,
                                                              int min_distance, int max_distance,
                                                              int max_candidates,
                                                              SearchDirection direction) const;

    /// Searches from a gene that was already found. Takes the nearest candidates.
    std::vector<StartCodonCandidate> FindStartCodonCandidatesFromNode(
        uint64_t origin_node, int min_distance, int max_distance, int max_candidates,
        SearchDirection direction) const;

    /// Position of the first start codon in the node, or -1.
    int FindStartCodonOffset(uint64_t node) const;

  private:
    template <typename Visit>
    void VisitByDistance(uint64_t origin, int max_distance, SearchDirection direction,
                         Visit visit) const;
    bool CanEnter(uint64_t node, const std::set<uint64_t>& visited) const;
    std::optional<uint64_t> FindNextNode(uint64_t node, SearchDirection direction,
                                         const std::set<uint64_t>& visited) const;
    int EstimateOrfLength(uint64_t node, int start_offset, SearchDirection direction) const;

    const SDBG& sdbg_;
    const std::vector<bool>& blocked_nodes_;
};

}  // namespace mcaat

#endif  // MCAAT_CAS_START_CODON_FINDER_H_
