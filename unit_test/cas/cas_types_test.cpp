#include "mcaat/cas/cas_types.h"

#include <gtest/gtest.h>

TEST(CasTypes, ExtractsGeneFamily) {
    EXPECT_EQ(ExtractGeneFamily("cas3_I_1.hmm"), "cas3");
    EXPECT_EQ(ExtractGeneFamily("cas8a1_I-A_1.hmm"), "cas8a1");
    EXPECT_EQ(ExtractGeneFamily("Cas3HD_0_I_1"), "cas3");
    EXPECT_EQ(ExtractGeneFamily("Cas1_0_I-A_1"), "cas1");
    EXPECT_EQ(ExtractGeneFamily("csm3gr7_III-A_2.hmm"), "csm3gr7");
}

TEST(CasTypes, ExtractsSubtypeTags) {
    EXPECT_EQ(ExtractSubtypeTags("csm3gr7_III-A_III-D_2.hmm"), (std::set<std::string>{"III-A", "III-D"}));
    EXPECT_EQ(ExtractSubtypeTags("cas12k_V-K_1.hmm"), (std::set<std::string>{"V-K"}));
    EXPECT_TRUE(ExtractSubtypeTags("cas3_I_1.hmm").empty());
}

class CasTypeRuleTest : public testing::Test {
protected:
    CasTypeRuleTest() {
        rule.mandatory_families = {{"cas9"}, {"csn2", "csn2a"}};
        rule.accessory_families = {{"cas2"}, {"cas1"}};
    }
    CasTypeRule rule;
};

TEST_F(CasTypeRuleTest, CountsSatisfiedSlots) {
    EXPECT_EQ(rule.CountMatchedMandatory({"csn2", "csn2a"}), 1);
    EXPECT_EQ(rule.CountMatchedTotal({"cas9", "csn2a", "cas1", "cas7"}), 3);
}

TEST_F(CasTypeRuleTest, FindsPositionsAndNeighbours) {
    EXPECT_EQ(rule.FindFamilyPosition("cas9"), 0);
    EXPECT_EQ(rule.FindFamilyPosition("cas1"), 3);
    EXPECT_EQ(rule.FindFamilyPosition("cas7"), -1);
    EXPECT_EQ(rule.GetFamiliesBeforePosition(2), (std::set<std::string>{"cas9", "csn2", "csn2a"}));
    EXPECT_EQ(rule.GetFamiliesAfterPosition(1), (std::set<std::string>{"cas2", "cas1"}));
}

TEST(TypeHypothesis, MandatoryGenesOutweighAllOthers) {
    TypeHypothesisResult mandatory, accessory;
    mandatory.mandatory_found = 1;
    mandatory.total_genes = 1;
    accessory.total_genes = 9;
    EXPECT_GT(mandatory.CassetteScore(), accessory.CassetteScore());
}
