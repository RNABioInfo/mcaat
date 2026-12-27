#ifndef MCAAT_CRISPR_ARRAYS_CYCLE_COVER_H_
#define MCAAT_CRISPR_ARRAYS_CYCLE_COVER_H_

#include <vector>

#include "graph/graph_types.h"

namespace mcaat {

/// Node -> number of cycles that contain it. A node counts once per cycle.
NodeCounts CountCyclesPerNode(const std::vector<NodePath>& cycles);

/// Drops cycles whose nodes all occur in other cycles. Some of these cycles can remain. Every node
/// stays covered and the order is kept. A set cover heuristic with a time limit of ten seconds
/// chooses the cycles to keep. A cycle must not contain a node twice.
std::vector<NodePath> RemoveRedundantCycles(const std::vector<NodePath>& cycles);

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_CYCLE_COVER_H_
