#include "graph/sequence_to_path.h"

#include <algorithm>
#include <cctype>
#include <gtest/gtest.h>

#include "graph/graph_types.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

namespace {

/// Array locus with its graph.
class SequenceToPathTest : public testing::Test {
  protected:
    SequenceToPathTest() : locus_(3, 5), graph_(TileReads(locus_.sequence)) {}

    CrisprLocus locus_;
    TestGraph graph_;
};

}  // namespace

TEST_F(SequenceToPathTest, MapsEachKmerToOneNode) {
    const NodePath path = SequenceToNodePath(locus_.spacers[0], graph_.Graph());
    ASSERT_EQ(path.size(), locus_.spacers[0].size() - (kKmerSize - 1));
    for (size_t i = 0; i + 1 < path.size(); ++i) {
        const NeighborList next = NeighborList::Outgoing(graph_.Graph(), path[i]);
        EXPECT_NE(std::find(next.begin(), next.end(), path[i + 1]), next.end()) << "step " << i;
    }
}

TEST_F(SequenceToPathTest, IgnoresCase) {
    std::string lower_case = locus_.spacers[0];
    for (char& base : lower_case) {
        base = static_cast<char>(std::tolower(static_cast<unsigned char>(base)));
    }
    EXPECT_EQ(SequenceToNodePath(lower_case, graph_.Graph()),
              SequenceToNodePath(locus_.spacers[0], graph_.Graph()));
}

TEST_F(SequenceToPathTest, SkipsShortUnknownAndInvalidSequences) {
    EXPECT_TRUE(SequenceToNodePath("ACGT", graph_.Graph()).empty());
    EXPECT_TRUE(SequenceToNodePath(RandomDna(999, 40), graph_.Graph()).empty());
    EXPECT_TRUE(SequenceToNodePath(std::string(30, 'N'), graph_.Graph()).empty());
}

// F6: each step appended the first base of the k-mer instead of the last one.
TEST_F(SequenceToPathTest, ReconstructsTheSequenceOfAPath) {
    const std::string sequence = locus_.sequence.substr(100, 200);
    EXPECT_EQ(NodePathToSequence(SequenceToNodePath(sequence, graph_.Graph()), graph_.Graph()),
              sequence);
    EXPECT_EQ(NodePathToSequence({}, graph_.Graph()), "");
}

}  // namespace mcaat
