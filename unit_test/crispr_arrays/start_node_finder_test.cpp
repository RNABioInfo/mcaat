#include "crispr_arrays/start_node_finder.h"

#include <algorithm>
#include <gtest/gtest.h>

#include "graph/graph_types.h"
#include "graph/sequence_to_path.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

namespace {

StartNodeBuckets Find(TestGraph& graph, const Settings::CycleFinderSettings& settings,
                      int threads = 2) {
    CapturedOutput quiet;
    return FindStartNodes(graph.Graph(), settings, threads);
}

}  // namespace

TEST(StartNodeFinder, FindsTheStartOfTheRepeat) {
    CrisprLocus locus(240, 5);
    TestGraph graph(TileReads(locus.sequence));
    const NodePath repeat = SequenceToNodePath(locus.repeat, graph.Graph());
    size_t start_nodes_in_repeat = 0;
    for (const auto& [bucket, nodes] : Find(graph, {})) {
        for (const uint64_t node : nodes) {
            start_nodes_in_repeat += std::count(repeat.begin(), repeat.end(), node);
        }
    }
    EXPECT_GT(start_nodes_in_repeat, 0u);
}

TEST(StartNodeFinder, RespectsMultiplicityAndLength) {
    CrisprLocus locus(241, 5);
    TestGraph graph(TileReads(locus.sequence));
    Settings::CycleFinderSettings settings;
    ASSERT_FALSE(Find(graph, settings).empty());
    settings.cycle_max_length = 30;  // a repeat and a spacer are about 62 nodes long
    EXPECT_TRUE(Find(graph, settings).empty());
    settings = {};
    settings.threshold_multiplicity = 1000000;
    EXPECT_TRUE(Find(graph, settings).empty());
}

TEST(StartNodeFinder, ResultDoesNotDependOnTheThreadCount) {
    CrisprLocus locus(242, 8);
    TestGraph graph(TileReads(locus.sequence));
    EXPECT_EQ(Find(graph, {}, 1), Find(graph, {}, 4));
}

}  // namespace mcaat
