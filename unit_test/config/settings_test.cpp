#include "config/settings.h"

#include <filesystem>
#include <gtest/gtest.h>
#include <map>
#include <stdexcept>
#include <string>

#include "support/test_support.h"

namespace mcaat {

namespace fs = std::filesystem;

using namespace test_support;

namespace {

Settings SettingsWithInput(const TempDir& dir) {
    WriteFile(dir.Path("reads.fa"), ">r\nACGT\n");
    Settings settings = ValidSettings(dir.Path("out"));
    settings.input_files = dir.Path("reads.fa");
    return settings;
}

}  // namespace

TEST(Settings, ValidSettingsHaveNoProblem) {
    const TempDir dir;
    EXPECT_EQ(SettingsWithInput(dir).ReportInvalidSettings(), "");
}

// F9: the documented minimum of 1 GB was rejected.
TEST(Settings, AcceptsExactlyOneGigabyte) {
    const TempDir dir;
    Settings settings = SettingsWithInput(dir);
    settings.ram = 1.0;
    EXPECT_TRUE(settings.ValidateSettings().at("RAM").valid);
    settings.ram = 0.99;
    EXPECT_FALSE(settings.ValidateSettings().at("RAM").valid);
}

TEST(Settings, ReportsEachInvalidValue) {
    const TempDir dir;
    Settings settings = SettingsWithInput(dir);
    settings.input_files = dir.Path("missing.fa");
    settings.threads = settings.MaxThreads() + 1;
    settings.ram = 1e9;
    settings.output_folder = "";
    settings.dna_sequence_settings.spacer_min_length = 60;
    const std::map<std::string, SettingCheck> result = settings.ValidateSettings();
    for (const char* const name :
         {"Input Files", "Threads", "RAM", "Output Folder", "Spacer Length"}) {
        EXPECT_FALSE(result.at(name).valid) << name;
    }
}

TEST(Settings, RejectsMoreThanTwoInputFiles) {
    const TempDir dir;
    Settings settings = SettingsWithInput(dir);
    const std::string file = settings.input_files;
    settings.input_files = file + " " + file;
    EXPECT_TRUE(settings.ValidateSettings().at("Input Files").valid);
    settings.input_files = file + " " + file + " " + file;
    EXPECT_FALSE(settings.ValidateSettings().at("Input Files").valid);
}

// F4: checking settings must not change the disk.
TEST(Settings, ValidationDoesNotCreateFolders) {
    const TempDir dir;
    SettingsWithInput(dir).ValidateSettings();
    EXPECT_FALSE(fs::exists(dir.Path("out")));
}

TEST(Settings, GraphPrefixAcceptsFolderOrPrefix) {
    const TempDir dir;
    WriteFile(dir.Path("g/graph.sdbg_info"), "x");
    Settings settings = ValidSettings(dir.Path("out"));
    EXPECT_EQ(settings.GraphPrefix(), dir.Path("out") + "/graph/graph");
    settings.graph_input = dir.Path("g");
    EXPECT_EQ(settings.GraphPrefix(), dir.Path("g") + "/graph");
    EXPECT_TRUE(settings.ValidateSettings().at("Input Graph").valid);
    settings.graph_input = dir.Path("g") + "/graph";
    EXPECT_TRUE(settings.ValidateSettings().at("Input Graph").valid);
    settings.graph_input = dir.Path("other");
    EXPECT_FALSE(settings.ValidateSettings().at("Input Graph").valid);
}

TEST(Settings, AssignKnowsOnlySettingsFileKeys) {
    Settings settings;
    EXPECT_TRUE(settings.Assign("cycle-min-length", "30", "--cycle-min-length"));
    EXPECT_EQ(settings.cycle_finder_settings.cycle_min_length, 30);
    EXPECT_FALSE(settings.Assign("benchmark", "b.txt", "--benchmark"));
}

TEST(Settings, FileKeysHaveDashesOrUnderscores) {
    const TempDir dir;
    WriteFile(dir.Path("s.txt"),
              "# comment\ninput_files = a.fa, b.fa\nram=2048M\nthreads=3\ncycle-max-length=90\n"
              "low-abundance=yes\nautoclean=false\nspacer-min-length=20\n");
    Settings settings;
    ASSERT_TRUE(settings.LoadFromFile(dir.Path("s.txt")));
    EXPECT_EQ(settings.input_files, "a.fa b.fa");
    EXPECT_DOUBLE_EQ(settings.ram, 2.0);
    EXPECT_EQ(settings.threads, 3u);
    EXPECT_EQ(settings.cycle_finder_settings.cycle_max_length, 90);
    EXPECT_TRUE(settings.cycle_finder_settings.low_abundance);
    EXPECT_FALSE(settings.autoclean);
    EXPECT_EQ(settings.dna_sequence_settings.spacer_min_length, 20);
}

// --thread fix: a bad thread count was ignored without a message.
TEST(Settings, FileWithAnInvalidValueIsRejected) {
    const TempDir dir;
    for (const char* const line :
         {"threads=4x", "threads=-1", "threads=0", "ram=lots", "low-abundance=maybe"}) {
        WriteFile(dir.Path("s.txt"), line);
        Settings settings;
        EXPECT_THROW(settings.LoadFromFile(dir.Path("s.txt")), std::runtime_error) << line;
    }
}

TEST(Settings, FileAcceptsThreadAsAliasOfThreads) {
    const TempDir dir;
    WriteFile(dir.Path("s.txt"), "thread=2\n");
    Settings settings;
    settings.LoadFromFile(dir.Path("s.txt"));
    EXPECT_EQ(settings.threads, 2u);
}

TEST(Settings, FileWithAnUnknownKeyGivesAWarning) {
    const TempDir dir;
    WriteFile(dir.Path("s.txt"), "treads=4\n");
    Settings settings;
    testing::internal::CaptureStderr();
    EXPECT_TRUE(settings.LoadFromFile(dir.Path("s.txt")));
    EXPECT_NE(testing::internal::GetCapturedStderr().find("treads"), std::string::npos);
}

TEST(Settings, LoadingAMissingFileFails) {
    Settings settings;
    EXPECT_FALSE(settings.LoadFromFile("/does/not/exist"));
}

}  // namespace mcaat
