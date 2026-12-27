#ifndef MCAAT_CRISPR_ARRAYS_CRISPR_REGION_H_
#define MCAAT_CRISPR_ARRAYS_CRISPR_REGION_H_

#include <cstddef>
#include <cstdint>
#include <vector>

#include "sdbg/sdbg.h"

#include "graph/graph_types.h"

namespace mcaat {

/// A strongly connected part of the graph that contains the cycles of one array.
struct CrisprRegion {
    NodeSet nodes;          ///< nodes of the region
    size_t edge_count = 0;  ///< edges between nodes of the region

    /// True when the node is part of the region.
    bool Contains(uint64_t node) const { return nodes.count(node) != 0; }
};

/// Strongly connected components with at least two nodes.
std::vector<NodePath> FindStronglyConnectedComponents(const SDBG& sdbg);

/// Splits the surroundings of the cycles into connected regions.
/// Invalidates every node of the graph that is more than `margin` steps away from all cycles.
std::vector<CrisprRegion> ExtractCrisprRegions(SDBG& sdbg, const std::vector<NodePath>& cycles,
                                               size_t margin);

/// The reads that start or end in the region. Reads must not be empty.
std::vector<NodePath> SelectReads(const CrisprRegion& region, const std::vector<NodePath>& reads);

/// The cycles that lie completely in the region.
std::vector<NodePath> SelectCycles(const CrisprRegion& region, const std::vector<NodePath>& cycles);

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_CRISPR_REGION_H_
