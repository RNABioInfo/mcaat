#include "cas/type_classifier.h"

#include <gtest/gtest.h>
#include <string>

#include "cas/cas_fixture.h"
#include "cas/cas_workflow.h"
#include "cas/profile_library.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

TEST(TypeClassifier, AssignsTheTypeOfTheMandatoryGene) {
    EXPECT_EQ(CasDetection::Instance().upstream.detected_type, "II-A");
}

TEST(TypeClassifier, MissingRuleFileIsNotFatal) {
    const CasLocus& locus = CasLocus::Instance();
    const CapturedOutput quiet;
    testing::internal::CaptureStderr();
    const CasWorkflow workflow(locus.graph->Graph(), locus.ProfilesDir(), "/does/not/exist.csv");
    EXPECT_NE(testing::internal::GetCapturedStderr().find("rules"), std::string::npos);
    EXPECT_EQ(workflow.ProfileSizes().size(), 2u);
}

TEST(TypeClassifier, ShippedRuleFileLoads) {
    const CasLocus& locus = CasLocus::Instance();
    const CapturedOutput quiet;
    testing::internal::CaptureStderr();
    const CasWorkflow workflow(locus.graph->Graph(), locus.ProfilesDir(),
                               std::string(MCAAT_SOURCE_DIR) + "/data/cas_rules.csv");
    EXPECT_EQ(testing::internal::GetCapturedStderr().find("Could not open"), std::string::npos);
}

TEST(TypeClassifier, NamesTheTypeOnlyWhenTheRuleIsSatisfied) {
    const CasLocus& locus = CasLocus::Instance();
    const CapturedOutput quiet;
    const ProfileLibrary library(locus.ProfilesDir());
    const TypeClassifier classifier(library, locus.RulesCsv());
    EXPECT_EQ(classifier.ClassifyCassette({}, {}, {"cas9"}), "II-A");
    EXPECT_EQ(classifier.ClassifyCassette({}, {}, {}), "Unknown");
}

}  // namespace mcaat
