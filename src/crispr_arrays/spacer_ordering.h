#ifndef MCAAT_CRISPR_ARRAYS_SPACER_ORDERING_H_
#define MCAAT_CRISPR_ARRAYS_SPACER_ORDERING_H_

#include <cstdint>
#include <vector>

#include "graph/graph_types.h"

namespace mcaat {

/// Order of the cycles of one array. Both confidences are between 0 and 1.
/// constraint_confidence is NaN when the reads give no constraint. sort_confidence is NaN when no
/// cycle can be placed or when all candidates of one position have score 0.
struct CycleOrder {
    std::vector<uint32_t> cycle_indices;  ///< positions in the list of cycles
    float constraint_confidence = 1.0;    ///< share of the constraints that were kept
    float sort_confidence = 1.0;          ///< how clear the choice was at each position
};

/// Orders the cycles of one region, and with them the spacers, by the reads that cross them.
///
/// A read that visits cycle A before cycle B gives the constraint A -> B. Only a spanning forest
/// of the most frequent constraints is kept, so none of them contradict each other. A topological
/// sort then gives the order. Cycles without a node of their own cannot be placed and are left out.
CycleOrder OrderCycles(const std::vector<NodePath>& reads, const std::vector<NodePath>& cycles);

/// The cycles in the given order. Skips indices that do not exist.
std::vector<NodePath> ArrangeCycles(const std::vector<uint32_t>& cycle_indices,
                                    const std::vector<NodePath>& cycles);

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_SPACER_ORDERING_H_
