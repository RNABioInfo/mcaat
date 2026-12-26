#include "mcaat/diagnostics/cycle_utils.h"

#include <gtest/gtest.h>

#include "mcaat/graph/array_to_nodes.h"
#include "support/test_support.h"

using namespace test_support;

TEST(CycleUtils, TrimsWhitespace) {
    std::string text = " \t reads.fq \n";
    trim_string(text);
    EXPECT_EQ(text, "reads.fq");
}

TEST(CycleUtils, SplitsInputFiles) {
    CapturedOutput quiet;
    Settings settings;
    settings.input_files = "a.fq b.fq";
    EXPECT_EQ(get_fastq_files_from_settings(settings).second.value(), "b.fq");
    settings.input_files = "a.fq";
    EXPECT_EQ(get_fastq_files_from_settings(settings).first, "a.fq");
    EXPECT_FALSE(get_fastq_files_from_settings(settings).second.has_value());
}

TEST(CycleUtils, FlattensTheCycleMap) {
    EXPECT_EQ(cycles_map_to_cycles({{1, {{1, 2}, {1, 3}}}, {4, {{4}}}}).size(), 3u);
}

// The function adds up the nodes of all cycles, although its name says "cycle count".
TEST(CycleUtils, CycleCountIsTheNumberOfNodes) { EXPECT_EQ(get_cycle_count({{1, 2, 3}, {4}}), 4); }

TEST(CycleUtils, SystemHasOneSpacerPerCycle) {
    CrisprLocus locus(500, 4);
    TestGraph graph(tile_reads(locus.sequence));
    std::vector<std::vector<uint64_t>> cycles;
    for (const auto& spacer : locus.spacers)
        cycles.push_back(SequenceToNodePath(locus.repeat + spacer + locus.repeat.substr(0, 22), graph.graph()));
    const auto [repeat, spacers, sequence] = get_systems(graph.graph(), cycles);
    EXPECT_EQ(spacers.size(), 4u);
    EXPECT_FALSE(sequence.empty());
}
