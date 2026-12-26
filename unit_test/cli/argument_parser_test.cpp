#include "mcaat/cli/argument_parser.h"

#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "support/test_support.h"

using namespace test_support;

namespace {

ParsedArguments parse(std::vector<const char*> arguments) {
    arguments.insert(arguments.begin(), "mcaat");
    return parse_arguments(static_cast<int>(arguments.size()), arguments.data());
}

std::string error_of(std::vector<const char*> arguments) {
    try {
        parse(std::move(arguments));
    } catch (const std::runtime_error& e) {
        return e.what();
    }
    return "";
}

}  // namespace

TEST(ArgumentParser, ReadsEveryOption) {
    const Settings s = parse({"--input-files", "a.fa", "b.fa", "--output-folder", "out", "--ram", "2G", "--threads", "3",
                              "--cycle-max-length", "90", "--cycle-min-length", "40", "--threshold-multiplicity", "15",
                              "--low-abundance", "true", "--autoclean", "false", "--min-spacer-len", "20",
                              "--max-spacer-len", "60", "--min-repeat-len", "21", "--max-repeat-len", "50",
                              "--benchmark", "b.txt"})
                           .settings;
    EXPECT_EQ(s.input_files, "a.fa b.fa");
    EXPECT_EQ(s.output_folder, "out");
    EXPECT_DOUBLE_EQ(s.ram, 2.0);
    EXPECT_EQ(s.threads, 3u);
    EXPECT_EQ(s.cycle_finder_settings.cycle_max_length, 90);
    EXPECT_EQ(s.cycle_finder_settings.cycle_min_length, 40);
    EXPECT_EQ(s.cycle_finder_settings.threshold_multiplicity, 15u);
    EXPECT_TRUE(s.cycle_finder_settings.low_abundance);
    EXPECT_FALSE(s.autoclean);
    EXPECT_EQ(s.dna_sequence_settings.spacer_min_length, 20);
    EXPECT_EQ(s.dna_sequence_settings.spacer_max_length, 60);
    EXPECT_EQ(s.dna_sequence_settings.repeat_min_length, 21);
    EXPECT_EQ(s.dna_sequence_settings.repeat_max_length, 50);
    EXPECT_EQ(s.benchmark_file, "b.txt");
    EXPECT_EQ(s.graph_folder, "out/graph");
}

// --thread fix: "--thread 4" was ignored and the default thread count was used.
TEST(ArgumentParser, AcceptsThreadAsAliasOfThreads) {
    EXPECT_EQ(parse({"--graph", "g", "--thread", "1"}).settings.threads, 1u);
}

TEST(ArgumentParser, RejectsInvalidThreadCounts) {
    for (const char* value : {"0", "-2", "4x", "two", ""})
        EXPECT_NE(error_of({"--graph", "g", "--threads", value}).find("--threads"), std::string::npos) << value;
}

TEST(ArgumentParser, RejectsUnknownOptionsWithASuggestion) {
    EXPECT_NE(error_of({"--graph", "g", "--treads", "4"}).find("did you mean --threads?"), std::string::npos);
    EXPECT_NE(error_of({"--graph", "g", "--outputfolder", "x"}).find("--output-folder"), std::string::npos);
    EXPECT_NE(error_of({"--graph", "g", "--completely-different", "x"}).find("Unknown argument"), std::string::npos);
    EXPECT_NE(error_of({"--graph", "g", "stray"}).find("Unknown argument: stray"), std::string::npos);
}

TEST(ArgumentParser, ReportsMissingValues) {
    EXPECT_NE(error_of({"--graph", "g", "--threads"}).find("Missing value for --threads"), std::string::npos);
    EXPECT_NE(error_of({"--graph", "g", "--ram", "--threads", "2"}).find("Missing value for --ram"), std::string::npos);
    EXPECT_NE(error_of({"--input-files"}).find("Missing value for --input-files"), std::string::npos);
}

TEST(ArgumentParser, RequiresInput) { EXPECT_NE(error_of({"--threads", "2"}).find("No input"), std::string::npos); }

TEST(ArgumentParser, AppliesDefaults) {
    const Settings s = parse({"--graph", "g"}).settings;
    EXPECT_GE(s.threads, 1u);
    EXPECT_LE(s.threads, s.max_threads());
    EXPECT_GT(s.ram, 0.0);
    EXPECT_EQ(s.output_folder.rfind("mcaat_run_", 0), 0u);
    EXPECT_FALSE(s.cycle_finder_settings.low_abundance);
}

TEST(ArgumentParser, CommandLineOverridesTheSettingsFile) {
    TempDir dir;
    write_file(dir.path("s.txt"), "threads=2\ninput-files=file.fa\ncycle-max-length=80\n");
    const std::string path = dir.path("s.txt");
    const Settings s = parse({"--threads", "1", "--input-files", "cli.fa", "--settings", path.c_str()}).settings;
    EXPECT_EQ(s.threads, 1u);
    EXPECT_EQ(s.input_files, "cli.fa");
    EXPECT_EQ(s.cycle_finder_settings.cycle_max_length, 80);
}

// F4: parsing created the output folders before anything was checked.
TEST(ArgumentParser, DoesNotTouchTheDisk) {
    TempDir dir;
    const std::string out = dir.path("out");
    parse({"--graph", "g", "--output-folder", out.c_str()});
    EXPECT_FALSE(fs::exists(out));
}

TEST(ArgumentParser, HelpShowsTheRealDefaults) {
    EXPECT_TRUE(parse({"--help"}).show_help);
    const std::string help = help_text();
    const Settings defaults;
    EXPECT_NE(help.find("Maximum cycle length  [default: " +
                        std::to_string(defaults.cycle_finder_settings.cycle_max_length) + "]"),
              std::string::npos);
    EXPECT_NE(help.find("--threads <num>"), std::string::npos);
}
