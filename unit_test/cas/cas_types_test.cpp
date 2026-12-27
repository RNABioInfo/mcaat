#include "cas/cas_types.h"

#include <gtest/gtest.h>
#include <set>
#include <string>

namespace mcaat {

namespace {

class CasTypeRuleTest : public testing::Test {
  protected:
    CasTypeRuleTest() {
        rule_.mandatory_families = {{"cas9"}, {"csn2", "csn2a"}};
        rule_.accessory_families = {{"cas2"}, {"cas1"}};
    }

    CasTypeRule rule_;
};

}  // namespace

TEST(CasTypes, ExtractsGeneFamily) {
    EXPECT_EQ(ExtractGeneFamily("cas3_I_1.hmm"), "cas3");
    EXPECT_EQ(ExtractGeneFamily("cas8a1_I-A_1.hmm"), "cas8a1");
    EXPECT_EQ(ExtractGeneFamily("Cas3HD_0_I_1"), "cas3");
    EXPECT_EQ(ExtractGeneFamily("Cas1_0_I-A_1"), "cas1");
    EXPECT_EQ(ExtractGeneFamily("csm3gr7_III-A_2.hmm"), "csm3gr7");
}

TEST(CasTypes, ExtractsSubtypeTags) {
    EXPECT_EQ(ExtractSubtypeTags("csm3gr7_III-A_III-D_2.hmm"),
              (std::set<std::string>{"III-A", "III-D"}));
    EXPECT_EQ(ExtractSubtypeTags("cas12k_V-K_1.hmm"), (std::set<std::string>{"V-K"}));
    EXPECT_TRUE(ExtractSubtypeTags("cas3_I_1.hmm").empty());
}

TEST_F(CasTypeRuleTest, CountsSatisfiedSlots) {
    EXPECT_EQ(rule_.CountMatchedMandatory({"csn2", "csn2a"}), 1);
    EXPECT_EQ(rule_.CountMatchedTotal({"cas9", "csn2a", "cas1", "cas7"}), 3);
}

TEST_F(CasTypeRuleTest, KnowsItsFamilies) {
    EXPECT_TRUE(rule_.MatchesFamily("csn2a"));
    EXPECT_TRUE(rule_.MatchesFamily("cas1"));
    EXPECT_FALSE(rule_.MatchesFamily("cas7"));
    EXPECT_EQ(rule_.AllFamilies(),
              (std::set<std::string>{"cas1", "cas2", "cas9", "csn2", "csn2a"}));
}

}  // namespace mcaat
