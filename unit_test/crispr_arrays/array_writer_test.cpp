#include "crispr_arrays/array_writer.h"

#include <filesystem>
#include <gtest/gtest.h>

#include "support/test_support.h"

namespace mcaat {

namespace fs = std::filesystem;

using namespace test_support;

namespace {

void Write(const std::vector<CrisprArray>& arrays, const TempDir& dir) {
    CapturedOutput quiet;
    WriteArrays(arrays, dir.Path());
}

}  // namespace

TEST(ArrayWriter, WritesRepeatVariantAndSpacers) {
    TempDir dir;
    Write({{"GGACGT", "ACGT", {"TTTT", "CCCC"}}, {"ACGT", "ACGT", {"AAAA"}}}, dir);
    const std::string text = ReadFile(dir.Path("CRISPR_Arrays_1.txt"));
    EXPECT_NE(text.find("# Arrays    : 2\n# Spacers   : 3\n"), std::string::npos);
    EXPECT_NE(text.find(">Array_1  spacers=2\nGGACGT\n        ACGT\tTTTT\n        ACGT\tCCCC\n\n"
                        ">Array_2  spacers=1\nACGT\n        ----\tAAAA\n\n"),
              std::string::npos);
}

TEST(ArrayWriter, StartsANewFileAfterTenThousandLines) {
    TempDir dir;
    const CrisprArray array = {"ACGT", "ACGT", std::vector<std::string>(5000, "TTTT")};
    Write({array, array, array}, dir);
    EXPECT_TRUE(fs::exists(dir.Path("CRISPR_Arrays_3.txt")));
    EXPECT_FALSE(fs::exists(dir.Path("CRISPR_Arrays_4.txt")));
}

TEST(ArrayWriter, WritesAHeaderWithoutArrays) {
    TempDir dir;
    Write({}, dir);
    EXPECT_NE(ReadFile(dir.Path("CRISPR_Arrays_1.txt")).find("# Arrays    : 0"), std::string::npos);
}

}  // namespace mcaat
