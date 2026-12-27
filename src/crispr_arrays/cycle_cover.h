#ifndef MCAAT_CRISPR_ARRAYS_CYCLE_COVER_H_
#define MCAAT_CRISPR_ARRAYS_CYCLE_COVER_H_

#include <vector>

#include "graph/graph_types.h"

namespace mcaat {

/// Node -> number of cycles that contain it. A node counts once per cycle.
NodeCounts CountCyclesPerNode(const std::vector<NodePath>& cycles);

/// Drops cycles whose nodes all occur in other cycles, but can leave some of them. Every node
/// stays covered and the order is kept. The cycles to keep come from a set cover heuristic that
/// stops after ten seconds. A cycle must not contain a node twice.
std::vector<NodePath> RemoveRedundantCycles(const std::vector<NodePath>& cycles);

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_CYCLE_COVER_H_
