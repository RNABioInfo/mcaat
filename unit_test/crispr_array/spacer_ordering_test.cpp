#include "mcaat/crispr_array/spacer_ordering.h"

#include <algorithm>

#include <gtest/gtest.h>

#include "mcaat/graph/array_to_nodes.h"
#include "support/test_support.h"

using namespace test_support;
using Edge = std::tuple<uint32_t, uint32_t>;

TEST(SpacerOrdering, GraphCountsNodesAndEdges) {
    Graph graph;
    graph.add_edge(1, 2);
    graph.add_edge(1, 3);
    EXPECT_EQ(graph.nodes.size(), 3u);
    EXPECT_EQ(graph.edge_count(), 2u);
}

TEST(SpacerOrdering, CombinationsKeepTheOrder) {
    EXPECT_EQ(every_possible_combination({1, 2, 3}), (std::vector<Edge>{{1, 2}, {1, 3}, {2, 3}}));
    EXPECT_TRUE(every_possible_combination({1}).empty());
}

TEST(SpacerOrdering, MapsOnlyNodesThatBelongToOneCycle) {
    const auto map = get_node_to_unique_cycle_map({{1, 2, 3}, {1, 4}});
    EXPECT_EQ(map.count(1), 0u);
    EXPECT_EQ(map.at(2), 0u);
    EXPECT_EQ(map.at(4), 1u);
}

TEST(SpacerOrdering, SelectsReadsAndCyclesOfTheGraph) {
    Graph graph;
    graph.add_edge(1, 2);
    graph.add_edge(2, 1);
    EXPECT_EQ(get_relevant_cycles(graph, {{1, 2}, {1, 9}}).size(), 1u);
    EXPECT_EQ(get_relevant_reads(graph, {{1, 2}, {8, 9}}).size(), 1u);
}

TEST(SpacerOrdering, MinimumCoverDropsRedundantSets) {
    auto chosen = solve_min_cover_problem({0, 1, 2, 3}, {{0, 1}, {0, 1, 2, 3}, {2}});
    EXPECT_EQ(chosen, (std::vector<size_t>{1}));
}

TEST(SpacerOrdering, MinimumCyclesCoverAllNodes) {
    std::vector<std::vector<uint64_t>> cycles = {{1, 2}, {1, 2, 3}, {4, 5}};
    get_minimum_cycles_for_full_coverage(cycles);
    std::sort(cycles.begin(), cycles.end());
    EXPECT_EQ(cycles, (std::vector<std::vector<uint64_t>>{{1, 2, 3}, {4, 5}}));
}

TEST(SpacerOrdering, TopologicalSortFollowsConstraints) {
    std::unordered_map<uint32_t, int> heuristic = {{0, 1}, {1, 1}, {2, 1}};
    float confidence = 0;
    const auto order =
        solve_constraints_with_topological_sort({{2, 0}, {0, 1}, {2, 1}}, heuristic, {0, 1, 2}, confidence);
    EXPECT_EQ(order, (std::vector<uint32_t>{2, 0, 1}));
    EXPECT_GE(confidence, 0.0f);
    EXPECT_LE(confidence, 1.0f);
}

TEST(SpacerOrdering, OrdersCyclesAndIgnoresInvalidIndices) {
    EXPECT_EQ(get_ordered_cycles({1, 7, 0}, {{10}, {20}}), (std::vector<std::vector<uint64_t>>{{20}, {10}}));
}

TEST(SpacerOrdering, ArrayFormsOneConnectedComponent) {
    CrisprLocus locus(90, 4, 200);
    TestGraph graph(tile_reads(locus.sequence));
    const auto nodes = SequenceToNodePath(locus.repeat, graph.graph());
    size_t components_with_repeat = 0;
    for (const auto& component : find_strongly_connected_components(graph.graph()))
        if (std::find(component.begin(), component.end(), nodes[0]) != component.end()) {
            ++components_with_repeat;
            EXPECT_GT(component.size(), 100u);
        }
    EXPECT_EQ(components_with_repeat, 1u);
}
