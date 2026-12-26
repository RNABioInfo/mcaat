#include "mcaat/cli/find_arrays_command.h"

#include <stdexcept>
#include <vector>

#include <omp.h>

#include <gtest/gtest.h>

#include "support/test_support.h"

using namespace test_support;

namespace {

int run(std::vector<std::string> arguments) {
    arguments.insert(arguments.begin(), "mcaat");
    std::vector<char*> argv;
    for (auto& argument : arguments) argv.push_back(argument.data());
    CapturedOutput quiet;
    return run_find_arrays(static_cast<int>(argv.size()), argv.data());
}

/// The part of an array file that does not contain the time of the run.
std::string arrays_in(const std::string& folder) {
    const std::string text = read_file(folder + "/CRISPR_Arrays_1.txt");
    const size_t start = text.find('>');
    return start == std::string::npos ? "" : text.substr(start);
}

}  // namespace

class FindArraysCommand : public testing::Test {
protected:
    void SetUp() override {
        write_fasta(dir.path("reads.fa"), tile_reads(locus.sequence));
        reads = dir.path("reads.fa");
        out = dir.path("out");
    }
    TempDir dir;
    CrisprLocus locus{600, 6};
    std::string reads, out;
};

TEST_F(FindArraysCommand, FindsThePlantedArray) {
    ASSERT_EQ(run({"--input-files", reads, "--output-folder", out, "--ram", "1G", "--threads", "2"}), 0);
    const std::string arrays = arrays_in(out);
    for (const auto& spacer : locus.spacers) {
        const bool found = arrays.find(spacer.substr(8, 15)) != std::string::npos ||
                           arrays.find(reverse_complement(spacer).substr(8, 15)) != std::string::npos;
        EXPECT_TRUE(found) << spacer;
    }
    EXPECT_FALSE(fs::exists(out + "/graph"));
    EXPECT_FALSE(fs::exists(out + "/cycles.txt"));
}

TEST_F(FindArraysCommand, RecordsEverySetting) {
    ASSERT_EQ(run({"--input-files", reads, "--output-folder", out, "--threads", "2"}), 0);
    const std::string parameters = read_file(out + "/parameters.json");
    for (const char* key : {"input_files", "graph_input", "output_folder", "benchmark_file", "ram_gb", "threads",
                            "autoclean", "threshold_multiplicity", "cycle_min_length", "cycle_max_length",
                            "low_abundance", "spacer_min_length", "spacer_max_length", "repeat_min_length",
                            "repeat_max_length"})
        EXPECT_NE(parameters.find('"' + std::string(key) + '"'), std::string::npos) << key;
}

TEST_F(FindArraysCommand, KeepsIntermediateFilesOnRequest) {
    ASSERT_EQ(run({"--input-files", reads, "--output-folder", out, "--threads", "2", "--autoclean", "false"}), 0);
    EXPECT_TRUE(fs::exists(out + "/graph/graph.sdbg_info"));
    EXPECT_TRUE(fs::exists(out + "/cycles.txt"));
}

// F1, from reads to the final file.
TEST_F(FindArraysCommand, ThreadCountDoesNotChangeTheArrays) {
    run({"--input-files", reads, "--output-folder", out, "--threads", "1"});
    const std::string expected = arrays_in(out);
    ASSERT_FALSE(expected.empty());
    run({"--input-files", reads, "--output-folder", dir.path("out4"), "--threads", "4"});
    EXPECT_EQ(arrays_in(dir.path("out4")), expected);
}

// F3: this deleted the graph the user passed with --graph.
TEST_F(FindArraysCommand, CleanupKeepsTheGraphOfTheUser) {
    run({"--input-files", reads, "--output-folder", out, "--threads", "2", "--autoclean", "false"});
    ASSERT_EQ(run({"--graph", out + "/graph", "--output-folder", out, "--threads", "2"}), 0);
    EXPECT_TRUE(fs::exists(out + "/graph/graph.sdbg_info"));
}

TEST_F(FindArraysCommand, CleanupKeepsUnrelatedFiles) {
    write_file(out + "/graph/notes.txt", "mine");
    write_file(out + "/thesis.txt", "mine");
    ASSERT_EQ(run({"--input-files", reads, "--output-folder", out, "--threads", "2"}), 0);
    EXPECT_EQ(read_file(out + "/graph/notes.txt"), "mine");
    EXPECT_EQ(read_file(out + "/thesis.txt"), "mine");
    EXPECT_FALSE(fs::exists(out + "/graph/graph.sdbg_info"));
}

// F4: invalid settings led to a question that deleted the whole output folder on "y".
TEST_F(FindArraysCommand, InvalidSettingsChangeNothing) {
    write_file(out + "/thesis.txt", "mine");
    testing::internal::CaptureStderr();
    EXPECT_THROW(run({"--input-files", reads, "--output-folder", out, "--threads", "100000"}), std::runtime_error);
    EXPECT_THROW(run({"--input-files", reads, "--output-folder", dir.path("new"), "--ram", "0.5G"}), std::runtime_error);
    EXPECT_NE(testing::internal::GetCapturedStderr().find("Threads"), std::string::npos);
    EXPECT_EQ(read_file(out + "/thesis.txt"), "mine");
    EXPECT_FALSE(fs::exists(dir.path("new")));
}

// --thread fix: parallel sections without an explicit count used all cores.
TEST_F(FindArraysCommand, ThreadCountAppliesToAllParallelSections) {
    run({"--input-files", reads, "--output-folder", out, "--threads", "2", "--autoclean", "false"});
    // MEGAHIT sets the count while it builds a graph, so use a finished graph here.
    omp_set_num_threads(4);
    ASSERT_EQ(run({"--graph", out + "/graph", "--output-folder", out, "--thread", "1"}), 0);
    EXPECT_EQ(omp_get_max_threads(), 1);
    EXPECT_NE(read_file(out + "/parameters.json").find("\"threads\": 1,"), std::string::npos);
}
