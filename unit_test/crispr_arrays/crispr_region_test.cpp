#include "crispr_arrays/crispr_region.h"

#include <algorithm>
#include <gtest/gtest.h>

#include "graph/graph_types.h"
#include "graph/sequence_to_path.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

TEST(CrisprRegion, ArrayFormsOneConnectedComponent) {
    CrisprLocus locus(90, 4, 200);
    TestGraph graph(TileReads(locus.sequence));
    const uint64_t repeat_node = SequenceToNodePath(locus.repeat, graph.Graph()).at(0);
    size_t components_with_repeat = 0;
    for (const NodePath& component : FindStronglyConnectedComponents(graph.Graph())) {
        if (std::count(component.begin(), component.end(), repeat_node) > 0) {
            ++components_with_repeat;
            EXPECT_GT(component.size(), 100u);
        }
    }
    EXPECT_EQ(components_with_repeat, 1u);
}

TEST(CrisprRegion, ExtractsTheSurroundingsOfACycle) {
    CrisprLocus locus(91, 4, 200);
    TestGraph graph(TileReads(locus.sequence));
    const NodePath cycle = SequenceToNodePath(
        locus.repeat + locus.spacers[1] + locus.repeat.substr(0, kKmerSize - 1), graph.Graph());
    const uint64_t far_node =
        SequenceToNodePath(locus.sequence.substr(0, kKmerSize), graph.Graph()).at(0);

    const std::vector<CrisprRegion> regions = ExtractCrisprRegions(graph.Graph(), {cycle}, 100);
    ASSERT_EQ(regions.size(), 1u);
    EXPECT_TRUE(regions[0].Contains(cycle[0]));
    EXPECT_GE(regions[0].edge_count, regions[0].nodes.size());
    EXPECT_FALSE(graph.Graph().IsValidEdge(far_node));
}

TEST(CrisprRegion, SelectsReadsAndCyclesOfTheRegion) {
    CrisprRegion region;
    region.nodes = {1, 2};
    EXPECT_EQ(SelectCycles(region, {{1, 2}, {1, 9}}), (std::vector<NodePath>{{1, 2}}));
    EXPECT_EQ(SelectReads(region, {{1, 9}, {9, 2}, {9, 1, 9}}),
              (std::vector<NodePath>{{1, 9}, {9, 2}}));
}

}  // namespace mcaat
