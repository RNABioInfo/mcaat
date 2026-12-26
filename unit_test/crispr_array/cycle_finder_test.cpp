#include "mcaat/crispr_array/cycle_finder.h"

#include <algorithm>
#include <set>

#include <gtest/gtest.h>

#include "mcaat/graph/array_to_nodes.h"
#include "support/test_support.h"

using namespace test_support;

namespace {

struct FinderRun {
    std::string file;
    std::unordered_map<uint64_t, std::vector<std::vector<uint64_t>>> cycles;
};

/// The search invalidates graph nodes, so every run loads the graph again.
FinderRun find_cycles(const TestGraph& graph, size_t threads, bool low_abundance = false) {
    TempDir out;
    SDBG sdbg;
    sdbg.LoadFromFile((graph.folder() + "/graph").c_str());
    Settings settings = valid_settings(out.path());
    settings.threads = threads;
    settings.cycle_finder_settings.low_abundance = low_abundance;
    settings.sdbg = &sdbg;
    CapturedOutput quiet;
    CycleFinder finder(settings);
    return {read_file(out.path("cycles.txt")), finder.results};
}

/// Several arrays that share spacers and differ in single bases. Their cycles overlap,
/// so the order in which start nodes are searched matters.
std::vector<std::string> overlapping_arrays() {
    std::vector<std::string> reads;
    for (unsigned array = 0; array < 6; ++array) {
        CrisprLocus locus(100 + array, 12);
        const auto exact = tile_reads(locus.sequence);
        reads.insert(reads.end(), exact.begin(), exact.end());
        std::string variant = locus.sequence;
        for (size_t i = 430; i + 100 < variant.size(); i += 97) variant[i] = variant[i] == 'A' ? 'C' : 'A';
        const auto mutated = tile_reads(variant, 100, 4);
        reads.insert(reads.end(), mutated.begin(), mutated.end());
    }
    return reads;
}

}  // namespace

TEST(CycleFinder, RequiresAGraph) {
    Settings settings = valid_settings("unused");
    EXPECT_THROW(CycleFinder finder(settings), std::runtime_error);
}

// Without the file, the next step finds no arrays and the run looks successful.
TEST(CycleFinder, ReportsAnUnwritableOutputFile) {
    TestGraph graph(tile_reads(random_dna(52, 500)));
    TempDir out;
    fs::create_directories(out.path("cycles.txt"));
    Settings settings = valid_settings(out.path());
    settings.sdbg = &graph.graph();
    CapturedOutput quiet;
    EXPECT_THROW(CycleFinder finder(settings), std::runtime_error);
}

TEST(CycleFinder, FindsOneCyclePerInnerSpacer) {
    CrisprLocus locus(50, 6);
    TestGraph graph(tile_reads(locus.sequence));
    const auto run = find_cycles(graph, 1);
    for (const auto& spacer : locus.spacers) {
        const auto nodes = SequenceToNodePath(spacer, graph.graph());
        bool found = false;
        for (const auto& entry : run.cycles)
            for (const auto& cycle : entry.second)
                found |= std::find(cycle.begin(), cycle.end(), nodes[nodes.size() / 2]) != cycle.end();
        EXPECT_TRUE(found) << spacer;
    }
    // A cycle is one repeat and one spacer long.
    for (const auto& entry : run.cycles)
        for (const auto& cycle : entry.second) EXPECT_EQ(cycle.size(), 29u + 33u);
}

TEST(CycleFinder, FindsNothingWithoutAnArray) {
    TestGraph graph(tile_reads(random_dna(51, 2000)));
    const auto run = find_cycles(graph, 2);
    EXPECT_TRUE(run.cycles.empty());
    EXPECT_EQ(run.file, "");
}

// F1: more threads found more and different cycles.
TEST(CycleFinder, ResultIsIdenticalForEveryThreadCount) {
    TestGraph graph(overlapping_arrays());
    const auto expected = find_cycles(graph, 1);
    ASSERT_GT(expected.cycles.size(), 6u);
    for (size_t threads : {2, 3, 4, 8}) {
        const auto run = find_cycles(graph, threads);
        EXPECT_EQ(run.cycles, expected.cycles) << threads << " threads";
        EXPECT_EQ(run.file, expected.file) << threads << " threads";
    }
}

TEST(CycleFinder, ResultIsIdenticalForRepeatedRuns) {
    TestGraph graph(overlapping_arrays());
    const auto expected = find_cycles(graph, 4);
    for (int i = 0; i < 5; ++i) EXPECT_EQ(find_cycles(graph, 4).file, expected.file);
}

// F12: --low-abundance had no effect. A spacer covered by a single read has edges of
// multiplicity one, which only the low-abundance mode keeps.
TEST(CycleFinder, LowAbundanceKeepsEdgesSeenOnce) {
    CrisprLocus locus(60, 5);
    auto reads = tile_reads(locus.sequence);
    const std::string rare_spacer = random_dna(777, 33);
    reads.push_back(locus.repeat + rare_spacer + locus.repeat);
    TestGraph graph(reads);
    const uint64_t rare_node = SequenceToNodePath(rare_spacer, graph.graph()).at(5);
    ASSERT_EQ(graph.graph().EdgeMultiplicity(rare_node), 1u);

    const auto contains_rare_node = [&](const FinderRun& run) {
        for (const auto& entry : run.cycles)
            for (const auto& cycle : entry.second)
                if (std::find(cycle.begin(), cycle.end(), rare_node) != cycle.end()) return true;
        return false;
    };
    EXPECT_TRUE(contains_rare_node(find_cycles(graph, 2, true)));
    EXPECT_FALSE(contains_rare_node(find_cycles(graph, 2, false)));
}
