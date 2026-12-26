// Tests the scoring functions of CasWorkflow (src/cas/cas_scoring.cpp).
#include "cas/cas_fixture.h"

TEST(CasScoring, FindsTheExactProteins) {
    auto& locus = test_support::CasLocus::instance();
    const auto& detection = CasDetection::instance();
    EXPECT_EQ(detection.upstream.genes.at(0).amino_acids, locus.upstream_protein);
    EXPECT_EQ(detection.downstream.genes.at(0).amino_acids, locus.downstream_protein);
}

TEST(CasScoring, TrueGenesScoreAboveTheThreshold) {
    const auto& detection = CasDetection::instance();
    const CasWorkflowParams defaults;
    EXPECT_GT(detection.upstream.genes.at(0).normalized_score, defaults.MIN_NORMALIZED_SCORE);
    EXPECT_GT(detection.downstream.genes.at(0).normalized_score, defaults.MIN_NORMALIZED_SCORE);
}
