#include "crispr_arrays/spacer_ordering.h"

#include <gtest/gtest.h>

#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

namespace {

/// Nodes 1 to 3 are the repeat. Every cycle has two nodes of its own.
const std::vector<NodePath> kCycles = {
    {1, 2, 3, 10, 11}, {1, 2, 3, 20, 21}, {1, 2, 3, 30, 31}, {1, 2, 3, 40, 41}};

CycleOrder Order(const std::vector<NodePath>& reads,
                 const std::vector<NodePath>& cycles = kCycles) {
    CapturedOutput quiet;
    return OrderCycles(reads, cycles);
}

}  // namespace

TEST(SpacerOrdering, FollowsTheReads) {
    const CycleOrder order =
        Order({{31, 1, 2, 3, 10}, {11, 1, 2, 3, 40}, {41, 1, 2, 3, 20}, {30, 31, 1, 2, 3, 10}});
    EXPECT_EQ(order.cycle_indices, (std::vector<uint32_t>{2, 0, 3, 1}));
}

// Cycles 0 and 1 compete for the second position.
TEST(SpacerOrdering, SortConfidenceIsBetweenZeroAndOne) {
    const CycleOrder order =
        Order({{30, 1, 10}, {30, 1, 10}, {30, 1, 20}, {30, 1, 20}, {30, 1, 20}});
    EXPECT_GE(order.sort_confidence, 0.0f);
    EXPECT_LE(order.sort_confidence, 1.0f);
}

TEST(SpacerOrdering, KeepsTheMoreFrequentOfTwoContradictingReads) {
    const std::vector<NodePath> cycles(kCycles.begin(), kCycles.begin() + 2);
    const CycleOrder order = Order({{10, 1, 20}, {10, 1, 20}, {20, 1, 10}}, cycles);
    EXPECT_EQ(order.cycle_indices, (std::vector<uint32_t>{0, 1}));
    EXPECT_LT(order.constraint_confidence, 1.0f);
}

TEST(SpacerOrdering, LeavesOutCyclesWithoutOwnNodes) {
    const CycleOrder order = Order({{10, 1, 20}}, {{1, 10}, {1, 20}, {1, 10, 20}, {1, 30}});
    for (const uint32_t index : order.cycle_indices) {
        EXPECT_NE(index, 2u);
    }
}

TEST(SpacerOrdering, ArrangesCyclesAndIgnoresInvalidIndices) {
    EXPECT_EQ(ArrangeCycles({1, 7, 0}, {{10}, {20}}), (std::vector<NodePath>{{20}, {10}}));
}

}  // namespace mcaat
