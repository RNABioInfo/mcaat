#ifndef MCAAT_CRISPR_ARRAYS_START_NODE_FINDER_H_
#define MCAAT_CRISPR_ARRAYS_START_NODE_FINDER_H_

#include <cstdint>
#include <functional>
#include <map>
#include <vector>

#include "sdbg/sdbg.h"

#include "config/settings.h"

namespace mcaat {

/// Start nodes grouped by the rounded-up log2 of their multiplicity, most frequent group first.
/// The nodes of a group are in ascending order.
using StartNodeBuckets = std::map<int, std::vector<uint64_t>, std::greater<int>>;

/// Finds the nodes where a cycle search can start: frequent nodes with several predecessors
/// that lie on a cycle of at most about cycle_max_length nodes (the probe accepts up to two more;
/// CycleSearch applies the exact limit).
/// The result does not depend on the thread count.
StartNodeBuckets FindStartNodes(const SDBG& sdbg, const Settings::CycleFinderSettings& settings,
                                int threads);

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_START_NODE_FINDER_H_
