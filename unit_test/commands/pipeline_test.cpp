#include "commands/pipeline.h"

#include <filesystem>
#include <gtest/gtest.h>
#include <memory>
#include <string>

#include "config/stopwatch.h"
#include "crispr_arrays/array_file_reader.h"
#include "support/test_support.h"

namespace mcaat {

namespace fs = std::filesystem;

using namespace test_support;

TEST(Pipeline, StepsTurnReadsIntoArrays) {
    const CrisprLocus locus(400, 6);
    const TempDir dir;
    WriteFasta(dir.Path("reads.fa"), TileReads(locus.sequence));
    Settings settings = ValidSettings(dir.Path("out"));
    settings.input_files = dir.Path("reads.fa");
    const CapturedOutput quiet;
    RunArtifacts artifacts = PrepareOutput(settings);
    BuildGraph(settings);
    const std::unique_ptr<SDBG> sdbg = LoadGraph(settings);
    FindCycles(settings, *sdbg);
    BuildArrays(settings);
    EXPECT_FALSE(ReadMappedArraysFromFolder(settings.output_folder, *sdbg).empty());
    RemoveIntermediateFiles(artifacts);
    EXPECT_TRUE(fs::exists(dir.Path("out/CRISPR_Arrays_1.txt")));
    EXPECT_FALSE(fs::exists(dir.Path("out/graph")));
    EXPECT_FALSE(fs::exists(dir.Path("out/cycles.txt")));
}

TEST(Pipeline, LoadsTheGraphOfAnEarlierRun) {
    TestGraph graph(TileReads(RandomDna(401, 500)));
    const CapturedOutput output;
    const Stopwatch stopwatch;
    EXPECT_EQ(LoadPrebuiltGraph(graph.Folder(), stopwatch)->size(), graph.Graph().size());
    EXPECT_EQ(LoadPrebuiltGraph(graph.Folder() + "/graph", stopwatch)->size(),
              graph.Graph().size());
    EXPECT_NE(output.Text().find("k=23"), std::string::npos);
}

// F3: with --graph no graph folder belongs to the run.
TEST(Pipeline, DoesNotRegisterAGraphGivenByTheUser) {
    const TempDir dir;
    WriteFile(dir.Path("out/graph/graph.sdbg_info"), "user data");
    Settings settings = ValidSettings(dir.Path("out"));
    settings.graph_input = dir.Path("out/graph");
    const CapturedOutput quiet;
    RunArtifacts artifacts = PrepareOutput(settings);
    RemoveIntermediateFiles(artifacts);
    EXPECT_EQ(ReadFile(dir.Path("out/graph/graph.sdbg_info")), "user data");
}

}  // namespace mcaat
