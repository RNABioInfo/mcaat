#include "mcaat/crispr_array/evaluation.h"

#include <gtest/gtest.h>

TEST(Evaluation, LevenshteinDistance) {
    EXPECT_EQ(get_levenshtein_distance("ACGT", "ACGT"), 0);
    EXPECT_EQ(get_levenshtein_distance("ACGT", "AGGT"), 1);
    EXPECT_EQ(get_levenshtein_distance("ACGT", "CGT"), 1);
    EXPECT_EQ(get_levenshtein_distance("", "ACG"), 3);
    EXPECT_EQ(get_levenshtein_distance("kitten", "sitting"), 3);
}

TEST(Evaluation, SimilarityIsRelativeToTheLongerString) {
    EXPECT_FLOAT_EQ(get_string_similarity("ACGT", "ACGT"), 1.0f);
    EXPECT_FLOAT_EQ(get_string_similarity("ACGT", "ACGA"), 0.75f);
    EXPECT_FLOAT_EQ(get_string_similarity("AAAA", "CCCC"), 0.0f);
}

TEST(Evaluation, CountsRepeatedSpacers) {
    EXPECT_EQ(get_number_of_duplicate_spacers({"ACG", "TTT"}, "ACGxACGxACGxTTT"), 2);
    EXPECT_EQ(get_number_of_duplicate_spacers({"GGG"}, "ACG"), 0);
}

TEST(Evaluation, ChoosesTheMostSimilarSequence) {
    EXPECT_EQ(get_most_similar_sequence("ACGT", {"TTTT", "ACGA", "GGGG"}), "ACGA");
    EXPECT_EQ(get_most_similar_sequence("ACGT", {}), "");
}
