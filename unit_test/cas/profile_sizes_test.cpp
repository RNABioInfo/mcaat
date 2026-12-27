#include "cas/profile_sizes.h"

#include <gtest/gtest.h>
#include <vector>

#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

TEST(ProfileSizes, ReadsLengthsAndSortsThem) {
    const TempDir dir;
    WriteFile(dir.Path("long.hmm"), "NAME long\nLENG  200\n");
    WriteFile(dir.Path("short.hmm"), "NAME short\nLENG  100\n");
    WriteFile(dir.Path("broken.hmm"), "NAME broken\n");
    WriteFile(dir.Path("readme.txt"), "LENG 5\n");
    const std::vector<ProfileSize> profiles = LoadProfileSizes(dir.Path());
    ASSERT_EQ(profiles.size(), 2u);
    EXPECT_EQ(profiles[0].filename, "short.hmm");
    EXPECT_EQ(profiles[0].min_aa, 85);
    EXPECT_EQ(profiles[0].max_aa, 125);
    EXPECT_EQ(profiles[0].min_bp, 255);
    EXPECT_EQ(profiles[1].length, 200);
}

TEST(ProfileSizes, MissingFolderGivesNoProfiles) {
    EXPECT_TRUE(LoadProfileSizes("/does/not/exist").empty());
}

}  // namespace mcaat
