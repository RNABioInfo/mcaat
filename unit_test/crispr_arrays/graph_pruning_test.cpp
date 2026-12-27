#include "crispr_arrays/graph_pruning.h"

#include <algorithm>
#include <gtest/gtest.h>

#include "graph/graph_types.h"
#include "graph/sequence_to_path.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

TEST(GraphPruning, RemovesALinearSequenceCompletely) {
    TestGraph graph(TileReads(RandomDna(220, 500)));
    const std::vector<uint64_t> tips = CollectTips(graph.Graph(), 2);
    ASSERT_FALSE(tips.empty());
    RemoveTips(graph.Graph(), tips);
    EXPECT_EQ(CountValidNodes(graph.Graph()), 0u);
}

TEST(GraphPruning, KeepsTheCyclesOfAnArray) {
    CrisprLocus locus(221, 5);
    TestGraph graph(TileReads(locus.sequence));
    RemoveTips(graph.Graph(), CollectTips(graph.Graph(), 2));
    const NodePath repeat = SequenceToNodePath(locus.repeat, graph.Graph());
    EXPECT_TRUE(graph.Graph().IsValidEdge(repeat.at(0)));
}

TEST(GraphPruning, TipsDoNotDependOnTheThreadCount) {
    std::vector<std::string> reads;
    for (unsigned seed = 0; seed < 20; ++seed) {
        reads.push_back(RandomDna(230 + seed, 100));
    }
    TestGraph graph(reads);
    const std::vector<uint64_t> tips = CollectTips(graph.Graph(), 1);
    EXPECT_GE(tips.size(), 20u);
    EXPECT_TRUE(std::is_sorted(tips.begin(), tips.end()));
    EXPECT_EQ(CollectTips(graph.Graph(), 4), tips);
}

TEST(GraphPruning, RemovesNodesSeenOnce) {
    const std::string rare = RandomDna(222, 100);
    const std::string frequent = RandomDna(223, 100);
    TestGraph graph({rare, frequent, frequent, frequent});
    const uint64_t rare_node = SequenceToNodePath(rare, graph.Graph()).at(40);
    const uint64_t frequent_node = SequenceToNodePath(frequent, graph.Graph()).at(40);
    EXPECT_GT(RemoveLowMultiplicityNodes(graph.Graph()), 0u);
    EXPECT_FALSE(graph.Graph().IsValidEdge(rare_node));
    EXPECT_TRUE(graph.Graph().IsValidEdge(frequent_node));
}

}  // namespace mcaat
