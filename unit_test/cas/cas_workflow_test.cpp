#include "cas/cas_workflow.h"

#include <gtest/gtest.h>

#include "cas/cas_fixture.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

TEST(CasWorkflow, LoadsAllProfiles) {
    EXPECT_EQ(CasDetection::Instance().profile_count, 2u);
}

TEST(CasWorkflow, SearchesBothSidesOfTheArray) {
    const CasDetection& detection = CasDetection::Instance();
    ASSERT_EQ(detection.upstream.genes.size(), 1u);
    ASSERT_EQ(detection.downstream.genes.size(), 1u);
    EXPECT_EQ(detection.upstream.genes[0].gene_family, "cas9");
    EXPECT_EQ(detection.downstream.genes[0].gene_family, "cas1");
}

TEST(CasWorkflow, SensitivityModeChangesTheParameters) {
    const CasLocus& locus = CasLocus::Instance();
    const CapturedOutput quiet;
    CasWorkflow workflow(locus.graph->Graph(), locus.ProfilesDir(), locus.RulesCsv());
    EXPECT_DOUBLE_EQ(workflow.Options().min_normalized_score, 0.15);
    workflow.ApplySensitivityMode(true);
    EXPECT_DOUBLE_EQ(workflow.Options().min_normalized_score, 0.2);
}

TEST(CasWorkflow, NoArraysGiveNoResults) {
    const CasLocus& locus = CasLocus::Instance();
    const CapturedOutput quiet;
    CasWorkflow workflow(locus.graph->Graph(), locus.ProfilesDir(), locus.RulesCsv());
    EXPECT_TRUE(workflow.DetectAllCassettes({}).empty());
}

}  // namespace mcaat
