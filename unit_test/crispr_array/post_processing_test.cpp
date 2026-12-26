#include "mcaat/crispr_array/post_processing.h"

#include <algorithm>

#include <gtest/gtest.h>

#include "mcaat/crispr_array/sequence_ops.h"
#include "support/test_support.h"

using namespace test_support;

namespace {

/// The cycle of a repeat and a spacer as CycleFinder writes it: one k-mer per node.
std::string cycle_line(const std::string& repeat, const std::string& spacer) {
    const std::string circle = repeat + spacer;
    const std::string text = circle + circle.substr(0, 22);
    std::string line;
    for (size_t i = 0; i < circle.size(); ++i) line += (i ? " " : "") + text.substr(i, 23);
    return line + "\n";
}

std::map<std::string, std::vector<std::string>> process(const std::string& cycles, TempDir& dir) {
    write_file(dir.path("cycles.txt"), cycles);
    Settings settings = valid_settings(dir.path());
    CapturedOutput quiet;
    PostProcessor processor(settings);
    processor.run_analysis();
    return processor.getSystems();
}

}  // namespace

TEST(PostProcessor, RebuildsRepeatAndSpacers) {
    CrisprLocus locus(80, 6);
    std::string cycles;
    for (const auto& spacer : locus.spacers) cycles += cycle_line(locus.repeat, spacer);
    TempDir dir;
    const auto arrays = process(cycles, dir);

    ASSERT_EQ(arrays.size(), 1u);
    EXPECT_EQ(arrays.begin()->second.size(), 6u);
    EXPECT_NE(arrays.begin()->first.find(locus.repeat.substr(5, 19)), std::string::npos);
    for (const auto& expected : locus.spacers) {
        const auto& spacers = arrays.begin()->second;
        EXPECT_TRUE(std::any_of(spacers.begin(), spacers.end(), [&](const std::string& spacer) {
            return spacer.find(expected.substr(8, 15)) != std::string::npos;
        })) << expected;
    }
}

TEST(PostProcessor, FileListsEachSpacerOnce) {
    CrisprLocus locus(81, 5);
    std::string cycles;
    for (int copy = 0; copy < 3; ++copy)
        for (const auto& spacer : locus.spacers) cycles += cycle_line(locus.repeat, spacer);
    TempDir dir;
    process(cycles, dir);
    const std::string text = read_file(dir.path("CRISPR_Arrays_1.txt"));
    for (const auto& spacer : locus.spacers) {
        const std::string core = spacer.substr(8, 15);
        const size_t first = text.find(core);
        ASSERT_NE(first, std::string::npos) << spacer;
        EXPECT_EQ(text.find(core, first + 1), std::string::npos) << spacer;
    }
}

TEST(PostProcessor, DropsRepeatsWithASingleSpacer) {
    CrisprLocus locus(82, 1);
    TempDir dir;
    EXPECT_TRUE(process(cycle_line(locus.repeat, locus.spacers[0]), dir).empty());
}

TEST(PostProcessor, HandlesEmptyAndMissingInput) {
    TempDir dir;
    EXPECT_TRUE(process("", dir).empty());
    Settings settings = valid_settings(dir.path("other"));
    PostProcessor processor(settings);
    processor.run_analysis();
    EXPECT_TRUE(processor.getSystems().empty());
}
