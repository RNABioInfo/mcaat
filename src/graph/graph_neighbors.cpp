#include "graph/graph_neighbors.h"

namespace mcaat {

NeighborList FindNeighbors(const SDBG& sdbg, uint64_t node, Direction direction) {
    return direction == Direction::kForward ? NeighborList::Outgoing(sdbg, node)
                                            : NeighborList::Incoming(sdbg, node);
}

uint64_t FindSimplePathNeighbor(const SDBG& sdbg, uint64_t node, Direction direction) {
    return direction == Direction::kForward ? sdbg.NextSimplePathEdge(node)
                                            : sdbg.PrevSimplePathEdge(node);
}

}  // namespace mcaat
