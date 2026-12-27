#include "config/text.h"

#include <gtest/gtest.h>
#include <string>
#include <vector>

namespace mcaat {

TEST(Text, StartsWithComparesTheBeginning) {
    EXPECT_TRUE(StartsWith("cas10-like", "cas10"));
    EXPECT_TRUE(StartsWith("cas", ""));
    EXPECT_FALSE(StartsWith("ca", "cas"));
    EXPECT_FALSE(StartsWith("xcas", "cas"));
}

TEST(Text, ToLowerKeepsOtherCharacters) {
    EXPECT_EQ(ToLower("Cas3HD-\xC4_1"), "cas3hd-\xC4_1");
}

TEST(Text, TrimRemovesOnlyOuterWhitespace) {
    EXPECT_EQ(Trim(" \t reads.fq \n", " \t\n\r"), "reads.fq");
    EXPECT_EQ(Trim("a b", " "), "a b");
    EXPECT_EQ(Trim("  ", " "), "");
}

TEST(Text, SplitWordsIgnoresRepeatedBlanks) {
    EXPECT_EQ(SplitWords(" a\t b\n"), (std::vector<std::string>{"a", "b"}));
    EXPECT_TRUE(SplitWords(" ").empty());
}

TEST(Text, SplitKeepsEmptyPartsExceptTheLast) {
    EXPECT_EQ(Split("a,,b,", ','), (std::vector<std::string>{"a", "", "b"}));
    EXPECT_TRUE(Split("", ',').empty());
}

TEST(Text, EditDistanceCountsEdits) {
    EXPECT_EQ(EditDistance("ACGT", "ACGT"), 0);
    EXPECT_EQ(EditDistance("ACGT", "AGGT"), 1);
    EXPECT_EQ(EditDistance("ACGT", "CGT"), 1);
    EXPECT_EQ(EditDistance("", "ACG"), 3);
    EXPECT_EQ(EditDistance("kitten", "sitting"), 3);
}

TEST(Text, FormatLocalTimeFollowsTheFormat) {
    EXPECT_EQ(FormatLocalTime(kReadableTimeFormat).size(), 19u);
    EXPECT_EQ(FormatLocalTime(kFileNameTimeFormat)[10], '_');
}

}  // namespace mcaat
