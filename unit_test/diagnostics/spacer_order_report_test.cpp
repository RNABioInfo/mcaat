#include "diagnostics/spacer_order_report.h"

#include <gtest/gtest.h>
#include <string>
#include <vector>

#include "graph/graph_types.h"
#include "graph/sequence_to_path.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

TEST(SpacerOrderReport, FindsReadsThatTouchACycle) {
    const CrisprLocus locus(510, 4);
    const std::vector<std::string> reads = TileReads(locus.sequence);
    TestGraph graph(reads);
    const TempDir dir;
    WriteFasta(dir.Path("reads.fa"), reads);
    Settings settings = ValidSettings(dir.Path());
    settings.input_files = dir.Path("reads.fa");
    const CapturedOutput quiet;
    const NodePath nodes = SequenceToNodePath(locus.repeat + locus.spacers[0], graph.Graph());
    const std::vector<NodePath> found = FindReadsOfCycles({nodes}, settings, graph.Graph());
    EXPECT_GT(found.size(), 0u);
    EXPECT_LT(found.size(), reads.size());
}

TEST(SpacerOrderReport, OrderingWithoutReadsGivesNothing) {
    TestGraph graph(TileReads(RandomDna(511, 500)));
    const CapturedOutput quiet;
    EXPECT_TRUE(OrderSpacers({}, graph.Graph(), {}).empty());
}

TEST(SpacerOrderReport, ReportCountsConfidenceLevels) {
    const std::string repeat(30, 'A');
    const CapturedOutput output;
    PrintConfidenceReport(
        {CrisprSystem{"S", repeat, {}, 0.9f, 0.9f}, CrisprSystem{"S", repeat, {}, 0.4f, 0.9f}});
    EXPECT_NE(output.Text().find("2 CRISPR Arrays"), std::string::npos);
    EXPECT_NE(output.Text().find("(1/2)"), std::string::npos);
}

TEST(SpacerOrderReport, BenchmarkComparesWithExpectedSequences) {
    const TempDir dir;
    WriteFile(dir.Path("expected.txt"), "ACGTACGT\n");
    Settings settings;
    settings.benchmark_file = dir.Path("expected.txt");
    const CapturedOutput output;
    PrintBenchmarkComparison(settings, {CrisprSystem{"ACGTACGT", "ACGT", {"TT"}, 1.0f, 1.0f}});
    EXPECT_NE(output.Text().find("100.00% sequence similarity"), std::string::npos);
}

}  // namespace mcaat
