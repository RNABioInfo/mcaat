#include "commands/detect_cas_command.h"

#include <gtest/gtest.h>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

namespace {

int RunCommand(std::vector<std::string> arguments) {
    arguments.insert(arguments.begin(), "detect-cas-genes");
    return RunQuietly(RunDetectCasGenes, std::move(arguments));
}

}  // namespace

TEST(DetectCasCommand, ReadsTheConfigFile) {
    const TempDir dir;
    WriteFile(dir.Path("c.txt"), "# comment\nprofiles_dir = /p\nbeam-width=7\nsensitivity=true\n");
    const DetectCasOptions config = ParseDetectCasConfigFile(dir.Path("c.txt"));
    EXPECT_EQ(config.profiles_dir, "/p");
    EXPECT_EQ(config.beam_width, 7);
    EXPECT_TRUE(config.sensitivity);
    EXPECT_THROW(ParseDetectCasConfigFile("/does/not/exist"), std::runtime_error);
}

TEST(DetectCasCommand, RequiresItsInputs) {
    EXPECT_THROW(RunCommand({}), std::runtime_error);
    EXPECT_THROW(RunCommand({"--arrays", "unused"}), std::runtime_error);
    EXPECT_THROW(RunCommand({"--arrays", "unused", "--graph", "unused"}), std::runtime_error);
}

TEST(DetectCasCommand, WritesTheDetectedGenes) {
    const CasLocus& locus = CasLocus::Instance();
    const TempDir dir;
    std::vector<std::string> reverse_spacers;
    for (const std::string& spacer : locus.spacers) {
        reverse_spacers.push_back(ReverseComplement(spacer));
    }
    WriteFile(dir.Path("CRISPR_Arrays_1.txt"), ArrayFileText(locus.repeat, locus.spacers));
    WriteFile(dir.Path("CRISPR_Arrays_2.txt"),
              ArrayFileText(ReverseComplement(locus.repeat), reverse_spacers));
    ASSERT_EQ(RunCommand({"--arrays", dir.Path(), "--graph", locus.graph->Folder(),
                          "--profiles-dir", locus.ProfilesDir(), "--rules-csv", locus.RulesCsv(),
                          "--output-folder", dir.Path("cas")}),
              0);
    const std::string text = ReadFile(dir.Path("cas/CAS_Systems_1.txt"));
    EXPECT_NE(text.find("cas9"), std::string::npos);
    EXPECT_NE(text.find("cas1"), std::string::npos);
}

}  // namespace mcaat
