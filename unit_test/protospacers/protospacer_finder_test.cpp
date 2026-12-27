#include "protospacers/protospacer_finder.h"

#include <algorithm>
#include <gtest/gtest.h>
#include <vector>

#include "graph/graph_types.h"
#include "protospacers/protospacer_fixture.h"

namespace mcaat {

namespace {

class ProtospacerFinderTest : public testing::Test {
  protected:
    /// Paths of the planted array by the first node of their spacer.
    SpacerToPaths FindPaths() {
        const ProtospacerFinder finder(data_.graph.Graph(), data_.Spacers());
        const SpacerBoundaries& boundaries = finder.Boundaries();
        return finder.FindProtospacerPaths(boundaries.entries, boundaries.exits,
                                           1)[data_.repeat_node];
    }

    ProtospacerFixture data_;
};

}  // namespace

// F5: the search refused to enter the first node of every spacer and found nothing.
TEST_F(ProtospacerFinderTest, FollowsASpacerFromEntryToExit) {
    const NodePath& spacer = data_.spacer_paths[2];
    const std::vector<NodePath> paths = FindPaths()[spacer.front()];
    // The last k-mer of the spacer has two outgoing edges, one into the array and one into
    // the phage. The graph stores them as two nodes, so the path may end one node earlier.
    EXPECT_TRUE(std::any_of(paths.begin(), paths.end(), [&](const NodePath& path) {
        return path.size() + 1 >= spacer.size() && path.size() <= spacer.size() &&
               std::equal(path.begin(), path.end(), spacer.begin());
    }));
}

TEST_F(ProtospacerFinderTest, NeverWalksThroughAnotherSpacer) {
    for (const auto& [first_node, paths] : FindPaths()) {
        for (const NodePath& spacer : data_.spacer_paths) {
            if (spacer.front() == first_node) continue;
            EXPECT_TRUE(std::all_of(paths.begin(), paths.end(), [&](const NodePath& path) {
                return std::count(path.begin(), path.end(), spacer.front()) == 0;
            }));
        }
    }
}

TEST_F(ProtospacerFinderTest, NoSpacersGiveNoPaths) {
    const ProtospacerFinder finder(data_.graph.Graph(), {});
    EXPECT_TRUE(finder.Boundaries().entries.empty());
    EXPECT_TRUE(finder.Boundaries().exits.empty());
    EXPECT_TRUE(finder.FindProtospacerPaths({}, {}, 1).empty());
}

}  // namespace mcaat
