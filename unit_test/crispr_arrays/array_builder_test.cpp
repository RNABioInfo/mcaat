#include "crispr_arrays/array_builder.h"

#include <algorithm>
#include <gtest/gtest.h>

#include "crispr_arrays/cycle_finder.h"
#include "graph/graph_types.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

namespace {

/// The cycle of a repeat and a spacer as CycleFinder writes it: one k-mer per node.
std::string CycleLine(const std::string& repeat, const std::string& spacer) {
    const std::string circle = repeat + spacer;
    const std::string text = circle + circle.substr(0, kKmerSize - 1);
    std::string line;
    for (size_t i = 0; i < circle.size(); ++i) {
        line += (i ? " " : "") + text.substr(i, kKmerSize);
    }
    return line + "\n";
}

std::vector<CrisprArray> BuildArrays(const std::string& cycles, const TempDir& dir) {
    WriteFile(dir.Path(kCyclesFileName), cycles);
    const Settings settings = ValidSettings(dir.Path());
    CapturedOutput quiet;
    return ArrayBuilder(settings).Run();
}

}  // namespace

TEST(ArrayBuilder, RebuildsRepeatAndSpacers) {
    CrisprLocus locus(80, 6);
    std::string cycles;
    for (const std::string& spacer : locus.spacers) {
        cycles += CycleLine(locus.repeat, spacer);
    }
    TempDir dir;
    const std::vector<CrisprArray> arrays = BuildArrays(cycles, dir);

    ASSERT_EQ(arrays.size(), 1u);
    const std::vector<std::string>& spacers = arrays[0].spacers;
    EXPECT_EQ(spacers.size(), 6u);
    EXPECT_NE(arrays[0].consensus.find(locus.repeat.substr(5, 19)), std::string::npos);
    for (const std::string& expected : locus.spacers) {
        EXPECT_TRUE(std::any_of(spacers.begin(), spacers.end(), [&](const std::string& spacer) {
            return spacer.find(expected.substr(8, 15)) != std::string::npos;
        })) << expected;
    }
}

TEST(ArrayBuilder, FileListsEachSpacerOnce) {
    CrisprLocus locus(81, 5);
    std::string cycles;
    for (int copy = 0; copy < 3; ++copy) {
        for (const std::string& spacer : locus.spacers) {
            cycles += CycleLine(locus.repeat, spacer);
        }
    }
    TempDir dir;
    BuildArrays(cycles, dir);
    const std::string text = ReadFile(dir.Path("CRISPR_Arrays_1.txt"));
    for (const std::string& spacer : locus.spacers) {
        const std::string core = spacer.substr(8, 15);
        const size_t first = text.find(core);
        ASSERT_NE(first, std::string::npos) << spacer;
        EXPECT_EQ(text.find(core, first + 1), std::string::npos) << spacer;
    }
}

TEST(ArrayBuilder, DropsRepeatsWithASingleSpacer) {
    CrisprLocus locus(82, 1);
    TempDir dir;
    EXPECT_TRUE(BuildArrays(CycleLine(locus.repeat, locus.spacers[0]), dir).empty());
}

TEST(ArrayBuilder, HandlesEmptyAndMissingInput) {
    TempDir dir;
    EXPECT_TRUE(BuildArrays("", dir).empty());
    const Settings settings = ValidSettings(dir.Path("other"));
    EXPECT_TRUE(ArrayBuilder(settings).Run().empty());
}

}  // namespace mcaat
