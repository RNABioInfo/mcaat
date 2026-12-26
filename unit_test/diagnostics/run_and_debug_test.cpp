#include "mcaat/diagnostics/run_and_debug.h"

#include <gtest/gtest.h>

#include "mcaat/graph/array_to_nodes.h"
#include "support/test_support.h"

using namespace test_support;

using System = std::tuple<std::string, std::string, std::vector<std::string>, float, float>;

TEST(RunAndDebug, FindsReadsThatTouchACycle) {
    CrisprLocus locus(510, 4);
    const auto reads = tile_reads(locus.sequence);
    TestGraph graph(reads);
    TempDir dir;
    write_fasta(dir.path("reads.fa"), reads);
    Settings settings = valid_settings(dir.path());
    settings.input_files = dir.path("reads.fa");
    CapturedOutput quiet;
    const auto nodes = SequenceToNodePath(locus.repeat + locus.spacers[0], graph.graph());
    const auto found = run_and_debug_finding_of_relevant_reads({nodes}, settings, graph.graph());
    EXPECT_GT(found.size(), 0u);
    EXPECT_LT(found.size(), reads.size());
}

TEST(RunAndDebug, OrderingWithoutReadsGivesNothing) {
    TestGraph graph(tile_reads(random_dna(511, 500)));
    CapturedOutput quiet;
    EXPECT_TRUE(run_and_debug_spacer_ordering({}, graph.graph(), {}).empty());
}

TEST(RunAndDebug, ReportCountsConfidenceLevels) {
    const std::string repeat(30, 'A');
    CapturedOutput output;
    run_and_debug_results({System{"S", repeat, {}, 0.9f, 0.9f}, System{"S", repeat, {}, 0.4f, 0.9f}});
    EXPECT_NE(output.text().find("2 CRISPR Arrays"), std::string::npos);
    EXPECT_NE(output.text().find("(1/2)"), std::string::npos);
}

TEST(RunAndDebug, BenchmarkComparesWithExpectedSequences) {
    TempDir dir;
    write_file(dir.path("expected.txt"), "ACGTACGT\n");
    Settings settings;
    settings.benchmark_file = dir.path("expected.txt");
    CapturedOutput output;
    run_and_debug_benchmark_results(settings, {System{"ACGTACGT", "ACGT", {"TT"}, 1.0f, 1.0f}});
    EXPECT_NE(output.text().find("100.00% sequence similarity"), std::string::npos);
}
