#include "crispr_arrays/cycle_cover.h"

#include <gtest/gtest.h>

namespace mcaat {

TEST(CycleCover, CountsEachCycleOncePerNode) {
    const std::unordered_map<uint64_t, int> expected = {{1, 2}, {2, 1}, {3, 1}};
    EXPECT_EQ(CountCyclesPerNode({{1, 2, 1}, {3, 1}}), expected);
}

TEST(CycleCover, KeepsTheFewestCyclesThatCoverAllNodes) {
    EXPECT_EQ(RemoveRedundantCycles({{1, 2}, {1, 2, 3}, {4, 5}}),
              (std::vector<NodePath>{{1, 2, 3}, {4, 5}}));
    EXPECT_EQ(RemoveRedundantCycles({{10, 11}, {10, 11, 12, 13}, {12}}),
              (std::vector<NodePath>{{10, 11, 12, 13}}));
}

TEST(CycleCover, AcceptsNoCycles) {
    EXPECT_TRUE(RemoveRedundantCycles({}).empty());
}

}  // namespace mcaat
