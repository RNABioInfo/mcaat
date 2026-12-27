#include "crispr_arrays/cycle_search.h"

#include <algorithm>
#include <gtest/gtest.h>
#include <set>

#include "crispr_arrays/start_node_finder.h"
#include "graph/graph_types.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

namespace {

class CycleSearchTest : public testing::Test {
  protected:
    CycleSearchTest() : locus_(250, 5), graph_(TileReads(locus_.sequence)) {
        CapturedOutput quiet;
        start_node_ = FindStartNodes(graph_.Graph(), settings_, 1).begin()->second.front();
    }

    CycleSearch::Result Search(const NodeBitmap& excluded) {
        return CycleSearch(graph_.Graph(), settings_, excluded).Run(start_node_);
    }

    NodeBitmap NothingExcluded() { return NodeBitmap(graph_.Graph().size()); }

    CrisprLocus locus_;
    TestGraph graph_;
    Settings::CycleFinderSettings settings_;
    uint64_t start_node_ = 0;
};

}  // namespace

TEST_F(CycleSearchTest, CyclesAreClosedSimplePathsThroughTheStartNode) {
    const CycleSearch::Result result = Search(NothingExcluded());
    ASSERT_FALSE(result.cycles.empty());
    for (const NodePath& cycle : result.cycles) {
        EXPECT_EQ(cycle.front(), start_node_);
        EXPECT_EQ(std::set<uint64_t>(cycle.begin(), cycle.end()).size(), cycle.size());
        for (size_t i = 0; i < cycle.size(); ++i) {
            const NeighborList next = NeighborList::Outgoing(graph_.Graph(), cycle[i]);
            EXPECT_NE(std::find(next.begin(), next.end(), cycle[(i + 1) % cycle.size()]),
                      next.end());
        }
    }
}

TEST_F(CycleSearchTest, AvoidsExcludedNodes) {
    const CycleSearch::Result all = Search(NothingExcluded());
    ASSERT_GT(all.cycles.size(), 1u);
    NodeBitmap excluded = NothingExcluded();
    const uint64_t spacer_node = all.cycles[0].back();
    excluded.Insert(spacer_node);
    for (const NodePath& cycle : Search(excluded).cycles) {
        EXPECT_EQ(std::count(cycle.begin(), cycle.end(), spacer_node), 0);
    }
    excluded.Insert(start_node_);
    EXPECT_TRUE(Search(excluded).cycles.empty());
}

TEST_F(CycleSearchTest, RespectsTheMinimumLength) {
    settings_.cycle_min_length = 90;
    EXPECT_TRUE(Search(NothingExcluded()).cycles.empty());
}

TEST_F(CycleSearchTest, ReportsTheNodesTheResultDependsOn) {
    const CycleSearch::Result result = Search(NothingExcluded());
    EXPECT_TRUE(result.DependsOnAny({result.cycles[0][5]}));
    EXPECT_FALSE(result.DependsOnAny({}));
    EXPECT_FALSE(result.DependsOnAny({graph_.Graph().size() + 1}));
}

}  // namespace mcaat
