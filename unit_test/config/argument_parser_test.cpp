#include "config/argument_parser.h"

#include <filesystem>
#include <gtest/gtest.h>
#include <optional>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "support/test_support.h"

namespace mcaat {

namespace fs = std::filesystem;

using namespace test_support;

namespace {

ParsedArguments Parse(std::vector<const char*> arguments) {
    arguments.insert(arguments.begin(), "mcaat");
    return ParseArguments(static_cast<int>(arguments.size()), arguments.data());
}

std::string ErrorOf(std::vector<const char*> arguments) {
    try {
        Parse(std::move(arguments));
    } catch (const std::runtime_error& e) {
        return e.what();
    }
    return "";
}

}  // namespace

TEST(ArgumentParser, ReadsEveryOption) {
    const Settings s = Parse({"--input-files",
                              "a.fa",
                              "b.fa",
                              "--output-folder",
                              "out",
                              "--ram",
                              "2G",
                              "--threads",
                              "3",
                              "--cycle-max-length",
                              "90",
                              "--cycle-min-length",
                              "40",
                              "--threshold-multiplicity",
                              "15",
                              "--low-abundance",
                              "true",
                              "--autoclean",
                              "false",
                              "--min-spacer-len",
                              "20",
                              "--max-spacer-len",
                              "60",
                              "--min-repeat-len",
                              "21",
                              "--max-repeat-len",
                              "50",
                              "--benchmark",
                              "b.txt"})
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
    EXPECT_EQ(Parse({"--graph", "g", "--thread", "1"}).settings.threads, 1u);
}

TEST(ArgumentParser, RejectsInvalidThreadCounts) {
    for (const char* const value : {"0", "-2", "4x", "two", ""}) {
        EXPECT_NE(ErrorOf({"--graph", "g", "--threads", value}).find("--threads"),
                  std::string::npos)
            << value;
    }
}

TEST(ArgumentParser, RejectsUnknownOptionsWithASuggestion) {
    EXPECT_NE(ErrorOf({"--graph", "g", "--treads", "4"}).find("did you mean --threads?"),
              std::string::npos);
    EXPECT_NE(ErrorOf({"--graph", "g", "--outputfolder", "x"}).find("--output-folder"),
              std::string::npos);
    EXPECT_NE(ErrorOf({"--graph", "g", "--completely-different", "x"}).find("Unknown argument"),
              std::string::npos);
    EXPECT_NE(ErrorOf({"--graph", "g", "stray"}).find("Unknown argument: stray"),
              std::string::npos);
}

TEST(ArgumentParser, ReportsMissingValues) {
    EXPECT_NE(ErrorOf({"--graph", "g", "--threads"}).find("Missing value for --threads"),
              std::string::npos);
    EXPECT_NE(ErrorOf({"--graph", "g", "--ram", "--threads", "2"}).find("Missing value for --ram"),
              std::string::npos);
    EXPECT_NE(ErrorOf({"--input-files"}).find("Missing value for --input-files"),
              std::string::npos);
}

TEST(ArgumentParser, RequiresInput) {
    EXPECT_NE(ErrorOf({"--threads", "2"}).find("No input"), std::string::npos);
}

TEST(ArgumentParser, AppliesDefaults) {
    const Settings s = Parse({"--graph", "g"}).settings;
    EXPECT_GE(s.threads, 1u);
    EXPECT_LE(s.threads, s.MaxThreads());
    EXPECT_GT(s.ram, 0.0);
    EXPECT_EQ(s.output_folder.rfind("mcaat_run_", 0), 0u);
    EXPECT_FALSE(s.cycle_finder_settings.low_abundance);
}

TEST(ArgumentParser, CommandLineOverridesTheSettingsFile) {
    const TempDir dir;
    WriteFile(dir.Path("s.txt"), "threads=2\ninput-files=file.fa\ncycle-max-length=80\n");
    const std::string path = dir.Path("s.txt");
    const Settings s =
        Parse({"--threads", "1", "--input-files", "cli.fa", "--settings", path.c_str()}).settings;
    EXPECT_EQ(s.threads, 1u);
    EXPECT_EQ(s.input_files, "cli.fa");
    EXPECT_EQ(s.cycle_finder_settings.cycle_max_length, 80);
}

// F4: parsing created the output folders before anything was checked.
TEST(ArgumentParser, DoesNotTouchTheDisk) {
    const TempDir dir;
    const std::string out = dir.Path("out");
    Parse({"--graph", "g", "--output-folder", out.c_str()});
    EXPECT_FALSE(fs::exists(out));
}

TEST(ArgumentParser, SubcommandStoresValuesUntilHelpOrAnUnknownArgument) {
    std::string text;
    const std::vector<SubcommandOption> options = {TextOption({"--text", "-t"}, text)};
    const auto parse = [&](std::vector<const char*> arguments) {
        arguments.insert(arguments.begin(), "subcommand");
        return ParseSubcommand(static_cast<int>(arguments.size()), arguments.data(), "Usage",
                               options);
    };
    const CapturedOutput output;
    EXPECT_EQ(parse({"--text", "a"}), std::nullopt);
    EXPECT_EQ(text, "a");
    EXPECT_EQ(parse({"-t", "b", "--help"}), 0);
    EXPECT_EQ(text, "b");
    EXPECT_EQ(output.Text(), "Usage");
    testing::internal::CaptureStderr();
    EXPECT_EQ(parse({"--text"}), 1);
    EXPECT_EQ(testing::internal::GetCapturedStderr(), "Unknown argument: --text\n");
}

TEST(ArgumentParser, HelpShowsTheRealDefaults) {
    EXPECT_TRUE(Parse({"--help"}).show_help);
    const std::string help = HelpText();
    const Settings defaults;
    EXPECT_NE(help.find("Maximum cycle length  [default: " +
                        std::to_string(defaults.cycle_finder_settings.cycle_max_length) + "]"),
              std::string::npos);
    EXPECT_NE(help.find("--threads <num>"), std::string::npos);
}

}  // namespace mcaat
