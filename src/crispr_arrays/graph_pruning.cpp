#include "crispr_arrays/graph_pruning.h"

#include <omp.h>

#include "crispr_arrays/coverage_filter.h"
#include "graph/graph_types.h"

namespace mcaat {

namespace {

/// Invalidates one tip and the nodes that become tips as a result.
void RemoveTip(SDBG& sdbg, uint64_t tip) {
    NodePath pending = {tip};
    while (!pending.empty()) {
        const uint64_t node = pending.back();
        pending.pop_back();
        if (sdbg.EdgeOutdegree(node) > 0 || !sdbg.IsValidEdge(node)) continue;

        const NeighborList parents = NeighborList::Incoming(sdbg, node);
        sdbg.SetInvalidEdge(node);
        for (const uint64_t parent : parents) {
            if (parent != node &&
                !IsTooRare(sdbg.EdgeMultiplicity(node), sdbg.EdgeMultiplicity(parent))) {
                pending.push_back(parent);
            }
        }
    }
}

}  // namespace

std::vector<uint64_t> CollectTips(const SDBG& sdbg, int threads) {
    std::vector<std::vector<uint64_t>> tips_per_thread(threads);

    // The graph is only read here. Each thread fills its own list. Static scheduling gives thread t
    // the t-th range of nodes, so the merged list is sorted.
#pragma omp parallel for num_threads(threads) schedule(static)
    for (uint64_t node = 0; node < sdbg.size(); ++node) {
        if (sdbg.IsValidEdge(node) && sdbg.EdgeOutdegree(node) == 0) {
            tips_per_thread[omp_get_thread_num()].push_back(node);
        }
    }

    std::vector<uint64_t> tips;
    for (const std::vector<uint64_t>& part : tips_per_thread) {
        tips.insert(tips.end(), part.begin(), part.end());
    }
    return tips;
}

uint64_t RemoveLowMultiplicityNodes(SDBG& sdbg) {
    uint64_t removed = 0;
    // The threads share only the validity bits. SetInvalidEdge is an atomic bit operation.
#pragma omp parallel for reduction(+ : removed)
    for (uint64_t node = 0; node < sdbg.size(); ++node) {
        if (sdbg.EdgeMultiplicity(node) <= 1) {
            sdbg.SetInvalidEdge(node);
            ++removed;
        }
    }
    return removed;
}

void RemoveTips(SDBG& sdbg, const std::vector<uint64_t>& tips) {
    for (const uint64_t tip : tips) {
        RemoveTip(sdbg, tip);
    }
}

uint64_t CountValidNodes(const SDBG& sdbg) {
    uint64_t count = 0;
    // The graph is only read here.
#pragma omp parallel for reduction(+ : count)
    for (uint64_t node = 0; node < sdbg.size(); ++node) {
        if (sdbg.IsValidEdge(node)) ++count;
    }
    return count;
}

}  // namespace mcaat
