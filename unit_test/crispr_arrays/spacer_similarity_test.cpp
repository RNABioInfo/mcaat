#include "crispr_arrays/spacer_similarity.h"

#include <gtest/gtest.h>

namespace mcaat {

TEST(SpacerSimilarity, SimilarityIsRelativeToTheLongerString) {
    EXPECT_FLOAT_EQ(StringSimilarity("ACGT", "ACGT"), 1.0f);
    EXPECT_FLOAT_EQ(StringSimilarity("ACGT", "ACGA"), 0.75f);
    EXPECT_FLOAT_EQ(StringSimilarity("AAAA", "CCCC"), 0.0f);
}

TEST(SpacerSimilarity, CountsRepeatedSpacers) {
    EXPECT_EQ(CountDuplicateSpacers({"ACG", "TTT"}, "ACGxACGxACGxTTT"), 2);
    EXPECT_EQ(CountDuplicateSpacers({"GGG"}, "ACG"), 0);
}

TEST(SpacerSimilarity, ChoosesTheMostSimilarSequence) {
    EXPECT_EQ(FindMostSimilarSequence("ACGT", {"TTTT", "ACGA", "GGGG"}), "ACGA");
    EXPECT_EQ(FindMostSimilarSequence("ACGT", {}), "");
}

}  // namespace mcaat
