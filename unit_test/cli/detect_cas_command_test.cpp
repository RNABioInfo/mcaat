#include "mcaat/cli/detect_cas_command.h"

#include <stdexcept>
#include <vector>

#include <gtest/gtest.h>

#include "support/test_support.h"

using namespace test_support;

namespace {

int run(std::vector<std::string> arguments) {
    arguments.insert(arguments.begin(), "detect-cas-genes");
    std::vector<char*> argv;
    for (auto& argument : arguments) argv.push_back(argument.data());
    CapturedOutput quiet;
    return run_detect_cas_genes(static_cast<int>(argv.size()), argv.data());
}

}  // namespace

TEST(DetectCasCommand, ReadsTheConfigFile) {
    TempDir dir;
    write_file(dir.path("c.txt"), "# comment\nprofiles_dir = /p\nbeam-width=7\nsensitivity=true\n");
    const auto config = parse_cas_config_file(dir.path("c.txt"));
    EXPECT_EQ(config.profiles_dir, "/p");
    EXPECT_EQ(config.beam_width, 7);
    EXPECT_TRUE(config.sensitivity);
    EXPECT_THROW(parse_cas_config_file("/does/not/exist"), std::runtime_error);
}

TEST(DetectCasCommand, RequiresItsInputs) {
    EXPECT_THROW(run({}), std::runtime_error);
    EXPECT_THROW(run({"--arrays", "unused"}), std::runtime_error);
    EXPECT_THROW(run({"--arrays", "unused", "--graph", "unused"}), std::runtime_error);
}

TEST(DetectCasCommand, WritesTheDetectedGenes) {
    CasLocus& locus = CasLocus::instance();
    TempDir dir;
    std::vector<std::string> reverse_spacers;
    for (const auto& spacer : locus.spacers) reverse_spacers.push_back(reverse_complement(spacer));
    write_file(dir.path("CRISPR_Arrays_1.txt"), array_file_text(locus.repeat, locus.spacers));
    write_file(dir.path("CRISPR_Arrays_2.txt"), array_file_text(reverse_complement(locus.repeat), reverse_spacers));
    ASSERT_EQ(run({"--arrays", dir.path(), "--graph", locus.graph->folder(), "--profiles-dir", locus.profiles_dir(),
                   "--rules-csv", locus.rules_csv(), "--output-folder", dir.path("cas")}),
              0);
    const std::string text = read_file(dir.path("cas/CAS_Systems_1.txt"));
    EXPECT_NE(text.find("cas9"), std::string::npos);
    EXPECT_NE(text.find("cas1"), std::string::npos);
}
