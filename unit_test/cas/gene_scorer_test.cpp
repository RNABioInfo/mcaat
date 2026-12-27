#include "cas/gene_scorer.h"

#include <gtest/gtest.h>
#include <vector>

#include "cas/cas_fixture.h"
#include "cas/start_codon_finder.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

TEST(GeneScorer, FindsTheExactProteins) {
    const CasLocus& locus = CasLocus::Instance();
    const CasDetection& detection = CasDetection::Instance();
    EXPECT_EQ(detection.upstream.genes.at(0).amino_acids, locus.upstream_protein);
    EXPECT_EQ(detection.downstream.genes.at(0).amino_acids, locus.downstream_protein);
}

TEST(GeneScorer, TrueGenesScoreAboveTheThreshold) {
    const CasDetection& detection = CasDetection::Instance();
    const CasWorkflowOptions defaults;
    EXPECT_GT(detection.upstream.genes.at(0).normalized_score, defaults.min_normalized_score);
    EXPECT_GT(detection.downstream.genes.at(0).normalized_score, defaults.min_normalized_score);
}

TEST(GeneScorer, OnlyTheMatchingProfileGivesAHighScore) {
    const CasLocus& locus = CasLocus::Instance();
    const DetectedCasGene& gene = CasDetection::Instance().downstream.genes.at(0);
    const ProfileLibrary library(locus.ProfilesDir());
    const CasWorkflowOptions options;
    const std::vector<bool> nothing_blocked;
    const GeneScorer scorer(locus.graph->Graph(), library, options);
    const int offset = StartCodonFinder(locus.graph->Graph(), nothing_blocked)
                           .FindStartCodonOffset(gene.start_node);
    const size_t match = library.Families().at("cas1").at(0);
    const size_t other = library.Families().at("cas9").at(0);
    const DetectedCasGene found = scorer.ScoreStartNodeWithProfile(
        gene.start_node, 7, offset, match, SearchDirection::kDownstream);
    EXPECT_TRUE(found.is_complete);
    EXPECT_EQ(found.distance_from_repeat, 7);
    EXPECT_EQ(found.amino_acids, gene.amino_acids);
    EXPECT_GT(scorer.ScoreForPrefilter(gene.start_node, offset, match), 1.0);
    EXPECT_LT(scorer.ScoreForPrefilter(gene.start_node, offset, other), 1.0);
}

}  // namespace mcaat
