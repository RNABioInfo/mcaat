#include "commands/find_arrays_command.h"

#include <filesystem>
#include <gtest/gtest.h>
#include <omp.h>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "support/test_support.h"

namespace mcaat {

namespace fs = std::filesystem;

using namespace test_support;

namespace {

int RunCommand(std::vector<std::string> arguments) {
    arguments.insert(arguments.begin(), "mcaat");
    return RunQuietly(RunFindArrays, std::move(arguments));
}

/// The part of an array file that does not contain the time of the run.
std::string ArraysIn(const std::string& folder) {
    const std::string text = ReadFile(folder + "/CRISPR_Arrays_1.txt");
    const size_t start = text.find('>');
    return start == std::string::npos ? "" : text.substr(start);
}

class FindArraysCommandTest : public testing::Test {
  protected:
    FindArraysCommandTest() { WriteFasta(reads_, TileReads(locus_.sequence)); }

    const TempDir dir_;
    const CrisprLocus locus_{600, 6};
    const std::string reads_ = dir_.Path("reads.fa");
    const std::string out_ = dir_.Path("out");
};

}  // namespace

TEST_F(FindArraysCommandTest, FindsThePlantedArray) {
    ASSERT_EQ(RunCommand({"--input-files", reads_, "--output-folder", out_, "--ram", "1G",
                          "--threads", "2"}),
              0);
    const std::string arrays = ArraysIn(out_);
    for (const std::string& spacer : locus_.spacers) {
        const bool found =
            arrays.find(spacer.substr(8, 15)) != std::string::npos ||
            arrays.find(ReverseComplement(spacer).substr(8, 15)) != std::string::npos;
        EXPECT_TRUE(found) << spacer;
    }
    EXPECT_FALSE(fs::exists(out_ + "/graph"));
    EXPECT_FALSE(fs::exists(out_ + "/cycles.txt"));
}

TEST_F(FindArraysCommandTest, RecordsEverySetting) {
    ASSERT_EQ(RunCommand({"--input-files", reads_, "--output-folder", out_, "--threads", "2"}), 0);
    const std::string parameters = ReadFile(out_ + "/parameters.json");
    for (const char* const key :
         {"input_files", "graph_input", "output_folder", "benchmark_file", "ram_gb", "threads",
          "autoclean", "threshold_multiplicity", "cycle_min_length", "cycle_max_length",
          "low_abundance", "spacer_min_length", "spacer_max_length", "repeat_min_length",
          "repeat_max_length"}) {
        EXPECT_NE(parameters.find('"' + std::string(key) + '"'), std::string::npos) << key;
    }
}

TEST_F(FindArraysCommandTest, KeepsIntermediateFilesOnRequest) {
    ASSERT_EQ(RunCommand({"--input-files", reads_, "--output-folder", out_, "--threads", "2",
                          "--autoclean", "false"}),
              0);
    EXPECT_TRUE(fs::exists(out_ + "/graph/graph.sdbg_info"));
    EXPECT_TRUE(fs::exists(out_ + "/cycles.txt"));
}

// F1, from reads to the final file.
TEST_F(FindArraysCommandTest, ThreadCountDoesNotChangeTheArrays) {
    RunCommand({"--input-files", reads_, "--output-folder", out_, "--threads", "1"});
    const std::string expected = ArraysIn(out_);
    ASSERT_FALSE(expected.empty());
    RunCommand({"--input-files", reads_, "--output-folder", dir_.Path("out4"), "--threads", "4"});
    EXPECT_EQ(ArraysIn(dir_.Path("out4")), expected);
}

// F3: the cleanup deleted the graph the user passed with --graph.
TEST_F(FindArraysCommandTest, CleanupKeepsTheGraphOfTheUser) {
    RunCommand({"--input-files", reads_, "--output-folder", out_, "--threads", "2", "--autoclean",
                "false"});
    ASSERT_EQ(RunCommand({"--graph", out_ + "/graph", "--output-folder", out_, "--threads", "2"}),
              0);
    EXPECT_TRUE(fs::exists(out_ + "/graph/graph.sdbg_info"));
}

TEST_F(FindArraysCommandTest, CleanupKeepsUnrelatedFiles) {
    WriteFile(out_ + "/graph/notes.txt", "mine");
    WriteFile(out_ + "/thesis.txt", "mine");
    ASSERT_EQ(RunCommand({"--input-files", reads_, "--output-folder", out_, "--threads", "2"}), 0);
    EXPECT_EQ(ReadFile(out_ + "/graph/notes.txt"), "mine");
    EXPECT_EQ(ReadFile(out_ + "/thesis.txt"), "mine");
    EXPECT_FALSE(fs::exists(out_ + "/graph/graph.sdbg_info"));
}

// F4: invalid settings led to a question that deleted the whole output folder on "y".
TEST_F(FindArraysCommandTest, InvalidSettingsChangeNothing) {
    WriteFile(out_ + "/thesis.txt", "mine");
    testing::internal::CaptureStderr();
    EXPECT_THROW(
        RunCommand({"--input-files", reads_, "--output-folder", out_, "--threads", "100000"}),
        std::runtime_error);
    EXPECT_THROW(
        RunCommand({"--input-files", reads_, "--output-folder", dir_.Path("new"), "--ram", "0.5G"}),
        std::runtime_error);
    EXPECT_NE(testing::internal::GetCapturedStderr().find("Threads"), std::string::npos);
    EXPECT_EQ(ReadFile(out_ + "/thesis.txt"), "mine");
    EXPECT_FALSE(fs::exists(dir_.Path("new")));
}

// --thread fix: parallel sections without an explicit count used all cores.
TEST_F(FindArraysCommandTest, ThreadCountAppliesToAllParallelSections) {
    RunCommand({"--input-files", reads_, "--output-folder", out_, "--threads", "2", "--autoclean",
                "false"});
    // MEGAHIT sets the count while it builds a graph, so use a finished graph here.
    omp_set_num_threads(4);
    ASSERT_EQ(RunCommand({"--graph", out_ + "/graph", "--output-folder", out_, "--thread", "1"}),
              0);
    EXPECT_EQ(omp_get_max_threads(), 1);
    EXPECT_NE(ReadFile(out_ + "/parameters.json").find("\"threads\": 1,"), std::string::npos);
}

}  // namespace mcaat
