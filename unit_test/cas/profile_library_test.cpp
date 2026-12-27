#include "cas/profile_library.h"

#include <gtest/gtest.h>
#include <string>

#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

namespace {

class ProfileLibraryTest : public testing::Test {
  protected:
    size_t IndexOf(const std::string& family) const { return library_.Families().at(family).at(0); }

    ProfileLibrary library_{CasLocus::Instance().ProfilesDir()};
};

}  // namespace

TEST_F(ProfileLibraryTest, IndexesProfilesByFamily) {
    ASSERT_EQ(library_.Sizes().size(), 2u);
    EXPECT_EQ(library_.Families().size(), 2u);
    EXPECT_NE(IndexOf("cas1"), IndexOf("cas9"));
}

TEST_F(ProfileLibraryTest, LoadsProfilesOnDemandAndAhead) {
    const HmmProfile* on_demand = library_.Profile(0);
    ASSERT_NE(on_demand, nullptr);
    library_.Preload({1});
    EXPECT_EQ(library_.Profile(0), on_demand);
    EXPECT_NE(library_.Profile(1), nullptr);
    EXPECT_EQ(library_.Profile(2), nullptr);
}

TEST_F(ProfileLibraryTest, DivergentFamiliesHaveALowerThreshold) {
    EXPECT_DOUBLE_EQ(library_.PartialScoreThreshold(IndexOf("cas9")), 0.10);
    EXPECT_DOUBLE_EQ(library_.PartialScoreThreshold(IndexOf("cas1")), 0.40);
    EXPECT_DOUBLE_EQ(library_.PartialScoreThreshold(99), 0.40);
}

TEST_F(ProfileLibraryTest, PenaltyGrowsWithTheLengthError) {
    const ProfileSize& size = library_.Sizes()[0];
    EXPECT_DOUBLE_EQ(library_.AaLengthPenalty(0, size.min_aa), 1.0);
    EXPECT_DOUBLE_EQ(library_.AaLengthPenalty(0, size.min_aa - 1), 0.85);
    EXPECT_DOUBLE_EQ(library_.AaLengthPenalty(0, size.min_aa / 2 - 1), 0.0);
    EXPECT_DOUBLE_EQ(library_.AaLengthPenalty(0, size.max_aa * 2), 0.0);
}

}  // namespace mcaat
