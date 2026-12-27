#ifndef MCAAT_CRISPR_ARRAYS_GRAPH_PRUNING_H_
#define MCAAT_CRISPR_ARRAYS_GRAPH_PRUNING_H_

#include <cstdint>
#include <vector>

#include "sdbg/sdbg.h"

namespace mcaat {

/// Valid nodes without a successor, in ascending order.
std::vector<uint64_t> CollectTips(const SDBG& sdbg, int threads);

/// Invalidates all nodes seen at most once and returns their number.
uint64_t RemoveLowMultiplicityNodes(SDBG& sdbg);

/// Invalidates the tips, and then the nodes that lose their last successor by that. A node that
/// IsTooRare() compared with the removed successor stays.
void RemoveTips(SDBG& sdbg, const std::vector<uint64_t>& tips);

/// Number of valid nodes in the graph.
uint64_t CountValidNodes(const SDBG& sdbg);

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_GRAPH_PRUNING_H_
