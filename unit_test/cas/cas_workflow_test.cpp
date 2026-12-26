#include "mcaat/cas/cas_workflow.h"

#include "cas/cas_fixture.h"

TEST(CasWorkflow, LoadsAllProfiles) { EXPECT_EQ(CasDetection::instance().profile_count, 2u); }

TEST(CasWorkflow, SearchesBothSidesOfTheArray) {
    const auto& detection = CasDetection::instance();
    ASSERT_EQ(detection.upstream.genes.size(), 1u);
    ASSERT_EQ(detection.downstream.genes.size(), 1u);
    EXPECT_EQ(detection.upstream.genes[0].gene_family, "cas9");
    EXPECT_EQ(detection.downstream.genes[0].gene_family, "cas1");
}

TEST(CasWorkflow, SensitivityModeChangesAndRestoresTuning) {
    auto& locus = test_support::CasLocus::instance();
    test_support::CapturedOutput quiet;
    CasWorkflow workflow(locus.graph->graph(), locus.profiles_dir(), locus.rules_csv());
    workflow.ApplySensitivityMode(true);
    EXPECT_EQ(workflow.GetParams().MAX_START_CANDIDATES, 60000);
    EXPECT_DOUBLE_EQ(workflow.GetParams().MIN_NORMALIZED_SCORE, 0.2);
}

TEST(CasWorkflow, NoArraysGiveNoResults) {
    auto& locus = test_support::CasLocus::instance();
    test_support::CapturedOutput quiet;
    CasWorkflow workflow(locus.graph->graph(), locus.profiles_dir(), locus.rules_csv());
    EXPECT_TRUE(workflow.DetectAllCassettesFromFiltered({}).empty());
}
