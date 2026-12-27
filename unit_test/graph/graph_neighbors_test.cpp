#include "graph/graph_neighbors.h"

#include <gtest/gtest.h>

#include "graph/sequence_to_path.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

namespace {

/// Graph of a random genome with the nodes of a part that has no branches.
struct UnbranchedPath {
    explicit UnbranchedPath(unsigned seed)
        : genome(RandomDna(seed, 600)),
          graph(TileReads(genome)),
          nodes(SequenceToNodePath(genome.substr(250, 60), graph.Graph())) {}

    std::string genome;
    TestGraph graph;
    NodePath nodes;
};

NodePath ListNeighbors(const SDBG& graph, uint64_t node, Direction direction) {
    const NeighborList neighbors = FindNeighbors(graph, node, direction);
    return NodePath(neighbors.begin(), neighbors.end());
}

}  // namespace

TEST(GraphNeighbors, FindsNeighborsOnASimplePath) {
    UnbranchedPath path(4);
    const SDBG& graph = path.graph.Graph();
    const uint64_t node = path.nodes[10];
    EXPECT_EQ(ListNeighbors(graph, node, Direction::kForward), NodePath{path.nodes[11]});
    EXPECT_EQ(ListNeighbors(graph, node, Direction::kBackward), NodePath{path.nodes[9]});
    EXPECT_EQ(FindSimplePathNeighbor(graph, node, Direction::kForward), path.nodes[11]);
    EXPECT_EQ(FindSimplePathNeighbor(graph, node, Direction::kBackward), path.nodes[9]);
}

TEST(GraphNeighbors, IgnoresInvalidatedNodes) {
    UnbranchedPath path(5);
    SDBG& graph = path.graph.Graph();
    graph.SetInvalidEdge(path.nodes[11]);
    EXPECT_TRUE(FindNeighbors(graph, path.nodes[10], Direction::kForward).empty());
    EXPECT_TRUE(FindNeighbors(graph, path.nodes[11], Direction::kForward).empty());
    const uint64_t next = FindSimplePathNeighbor(graph, path.nodes[10], Direction::kForward);
    EXPECT_TRUE(next == SDBG::kNullID);
}

}  // namespace mcaat
