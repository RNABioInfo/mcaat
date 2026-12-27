#ifndef MCAAT_GRAPH_GRAPH_NEIGHBORS_H_
#define MCAAT_GRAPH_GRAPH_NEIGHBORS_H_

#include <cstdint>

#include "sdbg/sdbg.h"

#include "graph/graph_types.h"

namespace mcaat {

/// Side of a node on which a walk continues.
enum class Direction {
    kForward,  ///< along the outgoing edges
    kBackward  ///< along the incoming edges
};

/// All neighbors of a node on one side; empty for an invalid node.
NeighborList FindNeighbors(const SDBG& sdbg, uint64_t node, Direction direction);

/// The next node of an unbranched path, or SDBG::kNullID where the path branches or ends.
uint64_t FindSimplePathNeighbor(const SDBG& sdbg, uint64_t node, Direction direction);

}  // namespace mcaat

#endif  // MCAAT_GRAPH_GRAPH_NEIGHBORS_H_
