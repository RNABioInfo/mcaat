#include "diagnostics/cycle_conversion.h"

#include <gtest/gtest.h>
#include <string>
#include <vector>

#include "graph/graph_types.h"
#include "graph/sequence_to_path.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

namespace {

/// The cycles that the spacers of an array form in the graph, in array order.
std::vector<NodePath> CyclesOf(const CrisprLocus& locus, const SDBG& sdbg) {
    std::vector<NodePath> cycles;
    for (const std::string& spacer : locus.spacers) {
        cycles.push_back(SequenceToNodePath(
            locus.repeat + spacer + locus.repeat.substr(0, kKmerSize - 1), sdbg));
    }
    return cycles;
}

}  // namespace

TEST(CycleConversion, SplitsInputFiles) {
    const CapturedOutput quiet;
    Settings settings;
    settings.input_files = "a.fq b.fq";
    EXPECT_EQ(SplitInputFiles(settings).second.value(), "b.fq");
    settings.input_files = "a.fq  b.fq ";
    EXPECT_EQ(SplitInputFiles(settings).second.value(), "b.fq");
    settings.input_files = "a.fq";
    EXPECT_EQ(SplitInputFiles(settings).first, "a.fq");
    EXPECT_FALSE(SplitInputFiles(settings).second.has_value());
}

TEST(CycleConversion, FlattensTheCycleMap) {
    EXPECT_EQ(FlattenCycles({{1, {{1, 2}, {1, 3}}}, {4, {{4}}}}).size(), 3u);
}

TEST(CycleConversion, CountsTheNodesOfAllCycles) {
    EXPECT_EQ(CountCycleNodes({{1, 2, 3}, {4}}), 4u);
}

TEST(CycleConversion, SystemHasOneSpacerPerCycle) {
    const CrisprLocus locus(500, 4);
    TestGraph graph(TileReads(locus.sequence));
    const CrisprSystem system = ReconstructSystem(graph.Graph(), CyclesOf(locus, graph.Graph()));
    EXPECT_EQ(system.spacers.size(), 4u);
    EXPECT_FALSE(system.sequence.empty());
}

TEST(CycleConversion, RepeatRegionLiesInTheRepeat) {
    const CrisprLocus locus(500, 4);
    TestGraph graph(TileReads(locus.sequence));
    const RepeatRegion region = FindRepeatRegion(graph.Graph(), CyclesOf(locus, graph.Graph()));
    EXPECT_FALSE(region.nodes.empty());
    EXPECT_NE(region.sequence.find(locus.repeat), std::string::npos);
}

TEST(CycleConversion, DotFileListsNodesAndEdges) {
    TestGraph graph(TileReads(RandomDna(501, 300)));
    const CapturedOutput output;
    PrintGraphAsDot(graph.Folder() + "/graph");
    EXPECT_NE(output.Text().find("digraph"), std::string::npos);
    EXPECT_NE(output.Text().find(" -> "), std::string::npos);
}

}  // namespace mcaat
