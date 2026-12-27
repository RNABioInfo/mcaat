#include "protospacers/phage_curator.h"

#include <gtest/gtest.h>
#include <sstream>
#include <string>
#include <vector>

#include "graph/graph_types.h"
#include "graph/sequence_to_path.h"
#include "protospacers/protospacer_finder.h"
#include "protospacers/protospacer_fixture.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

namespace {

/// Paths of exactly 20 steps through nodes of almost any multiplicity.
constexpr BeamSearchOptions kTwentySteps = {20, 20, 10, {1, 1000}};

/// The sequence lines of a FASTA file.
std::vector<std::string> ReadFastaSequences(const std::string& path) {
    std::istringstream fasta(ReadFile(path));
    std::vector<std::string> sequences;
    std::string line;
    while (std::getline(fasta, line)) {
        if (!line.empty() && line[0] != '>') sequences.push_back(line);
    }
    return sequences;
}

class PhageCuratorTest : public testing::Test {
  protected:
    /// Curator with the protospacer paths of the planted array.
    PhageCurator MakeCurator() {
        const CapturedOutput quiet;
        const ProtospacerFinder finder(data_.graph.Graph(), data_.Spacers());
        const SpacerBoundaries& boundaries = finder.Boundaries();
        return PhageCurator(data_.graph.Graph(),
                            finder.FindProtospacerPaths(boundaries.entries, boundaries.exits, 1),
                            data_.Spacers());
    }

    /// Nodes of a part of the phage without the spacer.
    NodePath PhageNodes() {
        return SequenceToNodePath(data_.phage.substr(100, 80), data_.graph.Graph());
    }

    ProtospacerFixture data_;
};

}  // namespace

TEST_F(PhageCuratorTest, RevalidatesAllNodes) {
    data_.graph.Graph().SetInvalidEdge(5);
    MakeCurator();
    EXPECT_TRUE(data_.graph.Graph().IsValidEdge(5));
}

TEST_F(PhageCuratorTest, BeamSearchFollowsTheOnlyPath) {
    const PhageCurator curator = MakeCurator();
    const NodePath nodes = PhageNodes();
    const std::vector<NodePath> paths =
        curator.FindBeamPaths(nodes[0], Direction::kForward, {}, kTwentySteps);
    ASSERT_EQ(paths.size(), 1u);
    EXPECT_EQ(paths[0], NodePath(nodes.begin(), nodes.begin() + 21));
}

TEST_F(PhageCuratorTest, BackwardBeamSearchReturnsNodesInWalkingOrder) {
    const PhageCurator curator = MakeCurator();
    const NodePath nodes = PhageNodes();
    const std::vector<NodePath> paths =
        curator.FindBeamPaths(nodes[30], Direction::kBackward, {}, kTwentySteps);
    ASSERT_EQ(paths.size(), 1u);
    EXPECT_EQ(paths[0], NodePath(nodes.rend() - 31, nodes.rend() - 10));
}

TEST_F(PhageCuratorTest, BeamSearchAvoidsForbiddenNodes) {
    const PhageCurator curator = MakeCurator();
    const NodePath nodes = PhageNodes();
    EXPECT_TRUE(
        curator.FindBeamPaths(nodes[0], Direction::kForward, {nodes[10]}, kTwentySteps).empty());
}

TEST_F(PhageCuratorTest, WritesLongExcerptsWithinTheLimit) {
    const PhageCurator curator = MakeCurator();
    const TempDir dir;
    {
        const CapturedOutput quiet;
        curator.WriteContiguousExcerpts(1200, dir.Path("contiguous.fa"));
        curator.WriteQualityExcerpts(1200, dir.Path("quality.fa"), 5);
        curator.WriteContiguousExcerpts(400, dir.Path("short.fa"));
    }
    const std::vector<std::string> contiguous = ReadFastaSequences(dir.Path("contiguous.fa"));
    ASSERT_FALSE(contiguous.empty());
    for (const std::string& sequence : contiguous) {
        EXPECT_GT(sequence.size(), 500u);
        EXPECT_LE(sequence.size(), 1200u);
    }
    const std::vector<std::string> quality = ReadFastaSequences(dir.Path("quality.fa"));
    ASSERT_FALSE(quality.empty());
    for (const std::string& sequence : quality) {
        EXPECT_GT(sequence.size(), 500u);
    }
    EXPECT_TRUE(ReadFastaSequences(dir.Path("short.fa")).empty());
}

}  // namespace mcaat
