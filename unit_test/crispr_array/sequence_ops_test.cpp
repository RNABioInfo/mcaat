#include "mcaat/crispr_array/sequence_ops.h"

#include <gtest/gtest.h>

#include "support/test_support.h"

using namespace sequence_ops;
using test_support::random_dna;

TEST(SequenceOps, GetKmers) {
    EXPECT_EQ(get_kmers("ACGTA", 3), (std::unordered_set<std::string>{"ACG", "CGT", "GTA"}));
    EXPECT_EQ(get_kmers("AAAA", 3).size(), 1u);
    EXPECT_TRUE(get_kmers("AC", 3).empty());
}

TEST(SequenceOps, GlueKmersRestoresTheSequence) {
    const std::string sequence = random_dna(1, 80);
    std::string walk;
    for (size_t i = 0; i + 23 <= sequence.size(); ++i) walk += (i ? " " : "") + sequence.substr(i, 23);
    EXPECT_EQ(glue_kmers(walk), sequence);
    EXPECT_EQ(glue_kmers(""), "");
}

TEST(SequenceOps, EditDistanceStopsAboveTheLimit) {
    EXPECT_EQ(edit_distance("ACGT", "ACGT", 2), 0);
    EXPECT_EQ(edit_distance("ACGT", "AGGT", 2), 1);
    EXPECT_EQ(edit_distance("ACGT", "ACG", 2), 1);
    EXPECT_GT(edit_distance("AAAAAAAA", "CCCCCCCC", 2), 2);
}

TEST(SequenceOps, ReverseComplementIsItsOwnInverse) {
    EXPECT_EQ(revcomp("AACGTN"), "NACGTT");
    const std::string sequence = random_dna(2, 100);
    EXPECT_EQ(revcomp(revcomp(sequence)), sequence);
}

TEST(SequenceOps, CanonicalFormIsTheSameForBothStrands) {
    const std::string sequence = random_dna(3, 40);
    EXPECT_EQ(canonical_seq(sequence), canonical_seq(revcomp(sequence)));
}

TEST(SequenceOps, ConsensusFollowsTheMajority) {
    const std::string sequence = random_dna(4, 36);
    std::string variant = sequence;
    variant[18] = variant[18] == 'A' ? 'C' : 'A';
    EXPECT_EQ(spoa_consensus({{sequence, 5}, {variant, 1}}), sequence);
}

TEST(SequenceOps, DetectsASharedTail) {
    const std::string tail = "GATTACAG";
    std::vector<std::string> spacers;
    for (unsigned i = 0; i < 8; ++i) spacers.push_back(random_dna(10 + i, 30) + tail);
    const int length = detect_tail_length(spacers);
    EXPECT_GE(length, static_cast<int>(tail.size()));
    EXPECT_LE(length, static_cast<int>(tail.size()) + 2);
}

TEST(SequenceOps, FindsNoTailInRandomSpacers) {
    std::vector<std::string> spacers;
    for (unsigned i = 0; i < 12; ++i) spacers.push_back(random_dna(40 + i, 33));
    EXPECT_EQ(detect_tail_length(spacers), 0);
}

TEST(SequenceOps, TailMustMatchTheFront) {
    const std::string front = "GATTACAGGTTCCATGCAAGT";
    EXPECT_TRUE(validate_tail_matches_front("GATTACAG", front));
    EXPECT_FALSE(validate_tail_matches_front("CCCCCCCC", front));
}

TEST(SequenceOps, Median) {
    std::vector<int> odd = {5, 1, 3}, even = {4, 1, 3, 2}, none;
    EXPECT_DOUBLE_EQ(median(odd), 3.0);
    EXPECT_DOUBLE_EQ(median(even), 2.5);
    EXPECT_DOUBLE_EQ(median(none), 0.0);
}

TEST(SequenceOps, RotationStartsAtTheMostFrequentKmer) {
    EXPECT_EQ(freq_rotation("AACCGGTT", {{"GGT", 9}, {"AAC", 1}}, 3).substr(0, 3), "GGT");
}

TEST(SequenceOps, DetectsTandemRepeats) {
    EXPECT_TRUE(is_tandem_repeat("ACGACGACGACGACGACGACGACG"));
    EXPECT_FALSE(is_tandem_repeat(random_dna(5, 36)));
}
