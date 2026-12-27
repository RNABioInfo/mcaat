#include "cas/hmm_profile.h"

#include <gtest/gtest.h>
#include <set>
#include <string>

#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

namespace {

class HmmProfileTest : public testing::Test {
  protected:
    void SetUp() override {
        WriteProfile(dir_.Path("p.hmm"), "test_profile", protein_);
        ASSERT_TRUE(profile_.LoadFromFile(dir_.Path("p.hmm")));
    }

    const TempDir dir_;
    const std::string protein_ = "MKLVWGHERDSTACIP";
    HmmProfile profile_;
};

}  // namespace

TEST_F(HmmProfileTest, ReadsHeaderAndStates) {
    EXPECT_EQ(profile_.Length(), 16);
    EXPECT_EQ(profile_.States().size(), 16u);
}

TEST_F(HmmProfileTest, EmissionPrefersTheExpectedAminoAcid) {
    for (int position = 1; position <= profile_.Length(); ++position) {
        EXPECT_GT(profile_.MatchLogOdds(position, protein_[position - 1]),
                  profile_.MatchLogOdds(position, 'Y'))
            << position;
    }
}

TEST_F(HmmProfileTest, MapsAminoAcidsToDistinctIndices) {
    std::set<int> indices;
    for (const char amino_acid : std::string("ACDEFGHIKLMNPQRSTVWY")) {
        indices.insert(HmmProfile::AminoAcidToIndex(amino_acid));
    }
    EXPECT_EQ(indices.size(), 20u);
}

TEST_F(HmmProfileTest, MissingFileIsReported) {
    HmmProfile profile;
    EXPECT_FALSE(profile.LoadFromFile("/does/not/exist.hmm"));
}

}  // namespace mcaat
