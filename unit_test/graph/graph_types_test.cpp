#include "graph/graph_types.h"

#include <gtest/gtest.h>

#include "graph/sequence_to_path.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

TEST(NeighborList, FollowsAPathInBothDirections) {
    const std::string sequence = RandomDna(200, 300);
    TestGraph graph(TileReads(sequence));
    const NodePath path = SequenceToNodePath(sequence.substr(100, 40), graph.Graph());
    const NeighborList next = NeighborList::Outgoing(graph.Graph(), path[3]);
    const NeighborList previous = NeighborList::Incoming(graph.Graph(), path[3]);
    ASSERT_EQ(next.size(), 1);
    ASSERT_EQ(previous.size(), 1);
    EXPECT_EQ(next[0], path[4]);
    EXPECT_EQ(previous[0], path[2]);
}

TEST(NeighborList, IsEmptyForAnInvalidNode) {
    const std::string sequence = RandomDna(201, 300);
    TestGraph graph(TileReads(sequence));
    const uint64_t node = SequenceToNodePath(sequence.substr(100, kKmerSize), graph.Graph()).at(0);
    graph.Graph().SetInvalidEdge(node);
    EXPECT_TRUE(NeighborList::Outgoing(graph.Graph(), node).empty());
    EXPECT_TRUE(NeighborList::Incoming(graph.Graph(), node).empty());
}

TEST(NeighborList, RemoveMovesTheLastNode) {
    NeighborList list;
    for (const uint64_t node : {10, 20, 30}) {
        list.Append(node);
    }
    list.Remove(0);
    EXPECT_EQ(NodePath(list.begin(), list.end()), (NodePath{30, 20}));
}

}  // namespace mcaat
