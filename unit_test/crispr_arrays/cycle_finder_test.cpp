#include "crispr_arrays/cycle_finder.h"

#include <algorithm>
#include <filesystem>
#include <gtest/gtest.h>
#include <stdexcept>
#include <utility>

#include "graph/sequence_to_path.h"
#include "support/test_support.h"

namespace mcaat {

namespace fs = std::filesystem;

using namespace test_support;

namespace {

struct FinderRun {
    std::string file;
    CycleMap cycles;
};

/// The search invalidates graph nodes, so every run loads the graph again.
FinderRun FindCycles(const TestGraph& graph, size_t threads, bool low_abundance = false) {
    TempDir out;
    SDBG sdbg;
    sdbg.LoadFromFile((graph.Folder() + "/graph").c_str());
    Settings settings = ValidSettings(out.Path());
    settings.threads = threads;
    settings.cycle_finder_settings.low_abundance = low_abundance;
    CapturedOutput quiet;
    CycleMap cycles = CycleFinder(settings, sdbg).Run();
    return {ReadFile(out.Path(kCyclesFileName)), std::move(cycles)};
}

bool ContainsNode(const FinderRun& run, uint64_t node) {
    for (const auto& [start_node, cycles] : run.cycles) {
        for (const NodePath& cycle : cycles) {
            if (std::find(cycle.begin(), cycle.end(), node) != cycle.end()) return true;
        }
    }
    return false;
}

/// Several arrays that share spacers and differ in single bases. Their cycles overlap,
/// so the order in which start nodes are searched matters.
std::vector<std::string> OverlappingArrays() {
    std::vector<std::string> reads;
    for (unsigned array = 0; array < 6; ++array) {
        CrisprLocus locus(100 + array, 12);
        const std::vector<std::string> exact = TileReads(locus.sequence);
        reads.insert(reads.end(), exact.begin(), exact.end());
        std::string variant = locus.sequence;
        for (size_t i = 430; i + 100 < variant.size(); i += 97) {
            variant[i] = variant[i] == 'A' ? 'C' : 'A';
        }
        const std::vector<std::string> mutated = TileReads(variant, 100, 4);
        reads.insert(reads.end(), mutated.begin(), mutated.end());
    }
    return reads;
}

}  // namespace

// Without the file, the next step finds no arrays and the run looks successful.
TEST(CycleFinder, ReportsAnUnwritableOutputFile) {
    TestGraph graph(TileReads(RandomDna(52, 500)));
    TempDir out;
    fs::create_directories(out.Path(kCyclesFileName));
    const Settings settings = ValidSettings(out.Path());
    CapturedOutput quiet;
    EXPECT_THROW(CycleFinder(settings, graph.Graph()).Run(), std::runtime_error);
}

TEST(CycleFinder, FindsOneCyclePerInnerSpacer) {
    CrisprLocus locus(50, 6);
    TestGraph graph(TileReads(locus.sequence));
    const FinderRun run = FindCycles(graph, 1);
    for (const std::string& spacer : locus.spacers) {
        const NodePath nodes = SequenceToNodePath(spacer, graph.Graph());
        EXPECT_TRUE(ContainsNode(run, nodes[nodes.size() / 2])) << spacer;
    }
    // A cycle is one repeat and one spacer long.
    for (const auto& [start_node, cycles] : run.cycles) {
        for (const NodePath& cycle : cycles) {
            EXPECT_EQ(cycle.size(), 29u + 33u);
        }
    }
}

TEST(CycleFinder, FindsNothingWithoutAnArray) {
    TestGraph graph(TileReads(RandomDna(51, 2000)));
    const FinderRun run = FindCycles(graph, 2);
    EXPECT_TRUE(run.cycles.empty());
    EXPECT_EQ(run.file, "");
}

// F1: more threads found more and different cycles.
TEST(CycleFinder, ResultIsIdenticalForEveryThreadCount) {
    TestGraph graph(OverlappingArrays());
    const FinderRun expected = FindCycles(graph, 1);
    ASSERT_GT(expected.cycles.size(), 6u);
    for (const size_t threads : {2, 3, 4, 8}) {
        const FinderRun run = FindCycles(graph, threads);
        EXPECT_EQ(run.cycles, expected.cycles) << threads << " threads";
        EXPECT_EQ(run.file, expected.file) << threads << " threads";
    }
}

TEST(CycleFinder, ResultIsIdenticalForRepeatedRuns) {
    TestGraph graph(OverlappingArrays());
    const FinderRun expected = FindCycles(graph, 4);
    for (int i = 0; i < 5; ++i) {
        EXPECT_EQ(FindCycles(graph, 4).file, expected.file);
    }
}

// F12: --low-abundance had no effect. A spacer covered by a single read has edges of
// multiplicity one, which only the low-abundance mode keeps.
TEST(CycleFinder, LowAbundanceKeepsEdgesSeenOnce) {
    CrisprLocus locus(60, 5);
    std::vector<std::string> reads = TileReads(locus.sequence);
    const std::string rare_spacer = RandomDna(777, 33);
    reads.push_back(locus.repeat + rare_spacer + locus.repeat);
    TestGraph graph(reads);
    const uint64_t rare_node = SequenceToNodePath(rare_spacer, graph.Graph()).at(5);
    ASSERT_EQ(graph.Graph().EdgeMultiplicity(rare_node), 1u);

    EXPECT_TRUE(ContainsNode(FindCycles(graph, 2, true), rare_node));
    EXPECT_FALSE(ContainsNode(FindCycles(graph, 2, false), rare_node));
}

}  // namespace mcaat
