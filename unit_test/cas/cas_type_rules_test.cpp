// Tests rule loading and type matching of CasWorkflow (src/cas/cas_type_rules.cpp).
#include "cas/cas_fixture.h"

TEST(CasTypeRules, AssignsTheTypeOfTheMandatoryGene) {
    EXPECT_EQ(CasDetection::instance().upstream.detected_type, "II-A");
}

TEST(CasTypeRules, MissingRuleFileIsNotFatal) {
    auto& locus = test_support::CasLocus::instance();
    test_support::CapturedOutput quiet;
    testing::internal::CaptureStderr();
    CasWorkflow workflow(locus.graph->graph(), locus.profiles_dir(), "/does/not/exist.csv");
    EXPECT_NE(testing::internal::GetCapturedStderr().find("rules"), std::string::npos);
    EXPECT_EQ(workflow.GetProfiles().size(), 2u);
}

TEST(CasTypeRules, ShippedRuleFileLoads) {
    auto& locus = test_support::CasLocus::instance();
    test_support::CapturedOutput quiet;
    testing::internal::CaptureStderr();
    CasWorkflow workflow(locus.graph->graph(), locus.profiles_dir(), std::string(MCAAT_SOURCE_DIR) + "/docs/_rules.csv");
    EXPECT_EQ(testing::internal::GetCapturedStderr().find("Could not open"), std::string::npos);
}
