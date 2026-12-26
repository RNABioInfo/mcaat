#include "mcaat/cas/profile.h"

#include <cmath>
#include <tuple>

#include <gtest/gtest.h>

#include "support/test_support.h"

using namespace test_support;

namespace {

std::vector<std::string> residues(const std::string& protein) {
    std::vector<std::string> result;
    for (char amino_acid : protein) result.emplace_back(1, amino_acid);
    return result;
}

}  // namespace

class ProfileTest : public testing::Test {
protected:
    void SetUp() override {
        write_profile(dir.path("p.hmm"), "test_profile", protein);
        ASSERT_TRUE(profile.LoadFromFile(dir.path("p.hmm")));
    }
    TempDir dir;
    const std::string protein = "MKLVWGHERDSTACIP";
    Profile profile;
};

TEST_F(ProfileTest, ReadsHeaderAndStates) {
    EXPECT_EQ(profile.GetName(), "test_profile");
    EXPECT_EQ(profile.GetLength(), 16);
    EXPECT_EQ(profile.GetStates().size(), 16u);
}

TEST_F(ProfileTest, EmissionPrefersTheExpectedAminoAcid) {
    for (int position = 1; position <= profile.GetLength(); ++position)
        EXPECT_GT(profile.GetMatchLogOdds(position, protein[position - 1]), profile.GetMatchLogOdds(position, 'Y'))
            << position;
}

TEST_F(ProfileTest, AlignmentScoresTheRightProteinHighest) {
    const double match = std::get<0>(profile.ViterbiAlign(residues(protein)));
    const double other = std::get<0>(profile.ViterbiAlign(residues("YYYYYYYYYYYYYYYY")));
    EXPECT_GT(match, 0.0);
    EXPECT_GT(match, other);
}

TEST_F(ProfileTest, MapsAminoAcidsToDistinctIndices) {
    std::set<int> indices;
    for (char amino_acid : std::string("ACDEFGHIKLMNPQRSTVWY")) indices.insert(profile.AminoAcidToIndex(amino_acid));
    EXPECT_EQ(indices.size(), 20u);
}

TEST(Profile, MissingFileIsReported) {
    Profile profile;
    EXPECT_FALSE(profile.LoadFromFile("/does/not/exist.hmm"));
}
