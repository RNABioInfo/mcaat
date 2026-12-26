#include "mcaat/config/settings.h"

#include <stdexcept>

#include <gtest/gtest.h>

#include "support/test_support.h"

using test_support::TempDir;
using test_support::write_file;

namespace {

Settings settings_with_input(const TempDir& dir) {
    write_file(dir.path("reads.fa"), ">r\nACGT\n");
    Settings settings = test_support::valid_settings(dir.path("out"));
    settings.input_files = dir.path("reads.fa");
    return settings;
}

}  // namespace

TEST(Settings, ValidSettingsHaveNoProblem) {
    TempDir dir;
    EXPECT_EQ(settings_with_input(dir).print_settings(), "");
}

// F9: the documented minimum of 1 GB was rejected.
TEST(Settings, AcceptsExactlyOneGigabyte) {
    TempDir dir;
    Settings settings = settings_with_input(dir);
    settings.ram = 1.0;
    EXPECT_TRUE(settings.validate_settings().at("RAM").first);
    settings.ram = 0.99;
    EXPECT_FALSE(settings.validate_settings().at("RAM").first);
}

TEST(Settings, ReportsEachInvalidValue) {
    TempDir dir;
    Settings settings = settings_with_input(dir);
    settings.input_files = dir.path("missing.fa");
    settings.threads = settings.max_threads() + 1;
    settings.ram = 1e9;
    settings.output_folder = "";
    settings.dna_sequence_settings.spacer_min_length = 60;
    const auto result = settings.validate_settings();
    for (const char* name : {"Input Files", "Threads", "RAM", "Output Folder", "Spacer Length"})
        EXPECT_FALSE(result.at(name).first) << name;
}

TEST(Settings, RejectsMoreThanTwoInputFiles) {
    TempDir dir;
    Settings settings = settings_with_input(dir);
    const std::string file = settings.input_files;
    settings.input_files = file + " " + file;
    EXPECT_TRUE(settings.validate_settings().at("Input Files").first);
    settings.input_files = file + " " + file + " " + file;
    EXPECT_FALSE(settings.validate_settings().at("Input Files").first);
}

// F4: checking settings must not change the disk.
TEST(Settings, ValidationDoesNotCreateFolders) {
    TempDir dir;
    settings_with_input(dir).validate_settings();
    EXPECT_FALSE(fs::exists(dir.path("out")));
}

TEST(Settings, GraphPrefixAcceptsFolderOrPrefix) {
    TempDir dir;
    write_file(dir.path("g/graph.sdbg_info"), "x");
    Settings settings = test_support::valid_settings(dir.path("out"));
    EXPECT_EQ(settings.graph_prefix(), dir.path("out") + "/graph/graph");
    settings.graph_input = dir.path("g");
    EXPECT_EQ(settings.graph_prefix(), dir.path("g") + "/graph");
    EXPECT_TRUE(settings.validate_settings().at("Input Graph").first);
    settings.graph_input = dir.path("g") + "/graph";
    EXPECT_TRUE(settings.validate_settings().at("Input Graph").first);
    settings.graph_input = dir.path("other");
    EXPECT_FALSE(settings.validate_settings().at("Input Graph").first);
}

TEST(SettingsFile, ReadsKeysWithDashesOrUnderscores) {
    TempDir dir;
    write_file(dir.path("s.txt"),
               "# comment\ninput_files = a.fa, b.fa\nram=2048M\nthreads=3\ncycle-max-length=90\n"
               "low-abundance=yes\nautoclean=false\nspacer-min-length=20\n");
    Settings settings;
    ASSERT_TRUE(settings.LoadFromFile(dir.path("s.txt")));
    EXPECT_EQ(settings.input_files, "a.fa b.fa");
    EXPECT_DOUBLE_EQ(settings.ram, 2.0);
    EXPECT_EQ(settings.threads, 3u);
    EXPECT_EQ(settings.cycle_finder_settings.cycle_max_length, 90);
    EXPECT_TRUE(settings.cycle_finder_settings.low_abundance);
    EXPECT_FALSE(settings.autoclean);
    EXPECT_EQ(settings.dna_sequence_settings.spacer_min_length, 20);
}

// --thread fix: a bad thread count was ignored without a message.
TEST(SettingsFile, RejectsInvalidValues) {
    TempDir dir;
    for (const char* line : {"threads=4x", "threads=-1", "threads=0", "ram=lots", "low-abundance=maybe"}) {
        write_file(dir.path("s.txt"), line);
        Settings settings;
        EXPECT_THROW(settings.LoadFromFile(dir.path("s.txt")), std::runtime_error) << line;
    }
}

TEST(SettingsFile, AcceptsThreadAsAlias) {
    TempDir dir;
    write_file(dir.path("s.txt"), "thread=2\n");
    Settings settings;
    settings.LoadFromFile(dir.path("s.txt"));
    EXPECT_EQ(settings.threads, 2u);
}

TEST(SettingsFile, WarnsAboutUnknownKeys) {
    TempDir dir;
    write_file(dir.path("s.txt"), "treads=4\n");
    Settings settings;
    testing::internal::CaptureStderr();
    EXPECT_TRUE(settings.LoadFromFile(dir.path("s.txt")));
    EXPECT_NE(testing::internal::GetCapturedStderr().find("treads"), std::string::npos);
}

TEST(SettingsFile, ReportsMissingFile) {
    Settings settings;
    EXPECT_FALSE(settings.LoadFromFile("/does/not/exist"));
}
