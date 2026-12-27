#include "crispr_arrays/sequence_ops.h"

#include <gtest/gtest.h>

#include "graph/graph_types.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

TEST(SequenceOps, DistinctKmers) {
    EXPECT_EQ(DistinctKmers("ACGTA", 3), (std::unordered_set<std::string>{"ACG", "CGT", "GTA"}));
    EXPECT_EQ(DistinctKmers("AAAA", 3).size(), 1u);
    EXPECT_TRUE(DistinctKmers("AC", 3).empty());
}

TEST(SequenceOps, GlueKmersRestoresTheSequence) {
    const std::string sequence = RandomDna(1, 80);
    std::string walk;
    for (size_t i = 0; i + kKmerSize <= sequence.size(); ++i) {
        walk += (i ? " " : "") + sequence.substr(i, kKmerSize);
    }
    EXPECT_EQ(GlueKmers(walk), sequence);
    EXPECT_EQ(GlueKmers(""), "");
}

TEST(SequenceOps, ConsensusFollowsTheMajority) {
    const std::string sequence = RandomDna(4, 36);
    std::string variant = sequence;
    variant[18] = variant[18] == 'A' ? 'C' : 'A';
    EXPECT_EQ(SpoaConsensus({sequence, sequence, sequence, variant}), sequence);
}

TEST(SequenceOps, DetectsASharedTail) {
    const std::string tail = "GATTACAG";
    std::vector<std::string> spacers;
    for (unsigned i = 0; i < 8; ++i) {
        spacers.push_back(RandomDna(10 + i, 30) + tail);
    }
    const size_t length = DetectTailLength(spacers);
    EXPECT_GE(length, tail.size());
    EXPECT_LE(length, tail.size() + 2);
}

TEST(SequenceOps, FindsNoTailInRandomSpacers) {
    std::vector<std::string> spacers;
    for (unsigned i = 0; i < 12; ++i) {
        spacers.push_back(RandomDna(40 + i, 33));
    }
    EXPECT_EQ(DetectTailLength(spacers), 0u);
}

TEST(SequenceOps, TailMustMatchTheFront) {
    const std::string front = "GATTACAGGTTCCATGCAAGT";
    EXPECT_TRUE(TailMatchesFront("GATTACAG", front));
    EXPECT_FALSE(TailMatchesFront("CCCCCCCC", front));
}

TEST(SequenceOps, Median) {
    EXPECT_DOUBLE_EQ(Median({5, 1, 3}), 3.0);
    EXPECT_DOUBLE_EQ(Median({4, 1, 3, 2}), 2.5);
    EXPECT_DOUBLE_EQ(Median({}), 0.0);
}

TEST(SequenceOps, RotationStartsAtTheMostFrequentKmer) {
    EXPECT_EQ(RotateToMostFrequentKmer("AACCGGTT", {{"GGT", 9}, {"AAC", 1}}, 3).substr(0, 3),
              "GGT");
}

}  // namespace mcaat
