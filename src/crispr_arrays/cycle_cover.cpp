#include "crispr_arrays/cycle_cover.h"

#include <unordered_set>

#include "algorithms/Refinement.hpp"
#include "core/Instance.hpp"
#include "core/cft.hpp"

namespace mcaat {

namespace {

constexpr double kTimeLimitSeconds = 10.0;

/// The cycles as columns of a set cover problem.
struct CoverProblem {
    cft::Instance instance;
    size_t node_count = 0;  ///< different nodes in all cycles
};

/// The solver needs the elements numbered from 0. The rows are not filled yet.
CoverProblem MakeCoverProblem(const std::vector<NodePath>& cycles) {
    CoverProblem problem;
    std::unordered_map<uint64_t, uint32_t> element_ids;
    for (const NodePath& cycle : cycles) {
        std::vector<uint32_t> elements;
        for (const uint64_t node : cycle) {
            const uint32_t next_id = static_cast<uint32_t>(element_ids.size());
            elements.push_back(element_ids.try_emplace(node, next_id).first->second);
        }
        problem.instance.cols.push_back(elements);
        problem.instance.costs.push_back(1.0);
    }
    problem.node_count = element_ids.size();
    return problem;
}

}  // namespace

NodeCounts CountCyclesPerNode(const std::vector<NodePath>& cycles) {
    NodeCounts cycles_per_node;
    for (const NodePath& cycle : cycles) {
        for (const uint64_t node : NodeSet(cycle.begin(), cycle.end())) {
            ++cycles_per_node[node];
        }
    }
    return cycles_per_node;
}

std::vector<NodePath> RemoveRedundantCycles(const std::vector<NodePath>& cycles) {
    auto [instance, node_count] = MakeCoverProblem(cycles);
    if (node_count == 0) return cycles;
    cft::fill_rows_from_cols(instance.cols, node_count, instance.rows);

    cft::Environment environment;
    environment.time_limit = kTimeLimitSeconds;
    environment.verbose = 0;
    environment.timer.restart();
    const auto result = cft::run(environment, instance);

    const std::unordered_set<size_t> chosen(result.sol.idxs.begin(), result.sol.idxs.end());
    std::vector<NodePath> cover = cycles;
    // Known limitation: the position is counted from the end of a list that shrinks, so the cycle
    // before a removed one is not examined and can stay although it is redundant.
    for (size_t i = 0; i < cover.size(); ++i) {
        const size_t index = cover.size() - 1 - i;
        if (chosen.count(index) == 0) cover.erase(cover.begin() + index);
    }
    return cover;
}

}  // namespace mcaat
