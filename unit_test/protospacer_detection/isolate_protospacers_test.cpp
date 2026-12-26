#include "mcaat/protospacer_detection/isolate_protospacers.h"

#include <algorithm>

#include <gtest/gtest.h>

#include "protospacer_detection/protospacer_fixture.h"

using GroupedPaths = std::map<uint64_t, std::map<uint64_t, std::vector<std::vector<uint64_t>>>>;

// F5: the search refused to enter the first node of every spacer and found nothing.
TEST(IsolateProtospacers, FollowsASpacerFromEntryToExit) {
    ProtospacerFixture data;
    IsolateProtospacers isolator(data.graph.graph(), {{data.repeat_node, data.spacer_nodes}});
    const auto nodes = isolator.getProtospacerNodes();
    const auto groups = isolator.DepthLimitedPathsFromInToOut(nodes.first, nodes.second, 50, 1);

    std::vector<std::vector<uint64_t>> paths;
    for (const auto& group : groups)
        for (const auto& cycle : group.second) paths.insert(paths.end(), cycle.second.begin(), cycle.second.end());
    // The last k-mer of the spacer has two outgoing edges, one into the array and one into
    // the phage. The graph stores them as two nodes, so the path may end one node earlier.
    const auto& spacer = data.spacer_nodes[2];
    const bool found = std::any_of(paths.begin(), paths.end(), [&](const auto& path) {
        return path.size() + 1 >= spacer.size() && path.size() <= spacer.size() &&
               std::equal(path.begin(), path.end(), spacer.begin());
    });
    EXPECT_TRUE(found);
}

TEST(IsolateProtospacers, NeverWalksThroughAnotherSpacer) {
    ProtospacerFixture data;
    IsolateProtospacers isolator(data.graph.graph(), {{data.repeat_node, data.spacer_nodes}});
    const auto nodes = isolator.getProtospacerNodes();
    for (const auto& group : isolator.DepthLimitedPathsFromInToOut(nodes.first, nodes.second, 50, 1))
        for (const auto& cycle : group.second)
            for (const auto& path : cycle.second)
                for (const auto& spacer : data.spacer_nodes)
                    if (spacer.front() != cycle.first) {
                        EXPECT_EQ(std::find(path.begin(), path.end(), spacer.front()), path.end());
                    }
}

TEST(IsolateProtospacers, NoSpacersGiveNoPaths) {
    ProtospacerFixture data;
    IsolateProtospacers isolator(data.graph.graph(), std::map<uint64_t, std::vector<std::vector<uint64_t>>>{});
    EXPECT_TRUE(isolator.getCycleNodes().empty());
    EXPECT_TRUE(isolator.DepthLimitedPathsFromInToOut({}, {}, 50, 1).empty());
}

TEST(IsolateProtospacers, PathFileCanBeReadBack) {
    ProtospacerFixture data;
    IsolateProtospacers isolator(data.graph.graph(), {{data.repeat_node, data.spacer_nodes}});
    test_support::TempDir dir;
    const GroupedPaths paths = {{7, {{8, {{1, 2, 3}, {4, 5}}}}}};
    isolator.WritePathsToFile(paths, dir.path("paths.txt"));
    EXPECT_EQ(isolator.ReadPathsFromFile(dir.path("paths.txt")), paths);
}
