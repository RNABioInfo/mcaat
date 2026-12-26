#include "mcaat/graph/graph_generic_func.h"

#include <gtest/gtest.h>

#include "mcaat/graph/array_to_nodes.h"
#include "support/test_support.h"

using namespace test_support;

TEST(GraphGenericFunc, FindsNeighboursOnASimplePath) {
    const std::string genome = random_dna(4, 600);
    TestGraph graph(tile_reads(genome));
    const auto path = SequenceToNodePath(genome.substr(250, 60), graph.graph());

    std::unordered_set<uint64_t> outgoing, incoming;
    graph_generic_func::_GetOutgoings(path[10], outgoing, graph.graph());
    graph_generic_func::_GetIncomings(path[10], incoming, graph.graph());
    EXPECT_EQ(outgoing, (std::unordered_set<uint64_t>{path[11]}));
    EXPECT_EQ(incoming, (std::unordered_set<uint64_t>{path[9]}));
}

TEST(GraphGenericFunc, IgnoresInvalidatedNodes) {
    const std::string genome = random_dna(5, 600);
    TestGraph graph(tile_reads(genome));
    const auto path = SequenceToNodePath(genome.substr(250, 60), graph.graph());
    graph.graph().SetInvalidEdge(path[11]);

    std::unordered_set<uint64_t> outgoing;
    graph_generic_func::_GetOutgoings(path[10], outgoing, graph.graph());
    EXPECT_TRUE(outgoing.empty());
    graph_generic_func::_GetOutgoings(path[11], outgoing, graph.graph());
    EXPECT_TRUE(outgoing.empty());
}
