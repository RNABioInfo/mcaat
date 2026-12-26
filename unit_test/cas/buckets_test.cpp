#include "mcaat/cas/buckets.h"

#include <gtest/gtest.h>

#include "support/test_support.h"

using namespace test_support;

TEST(ProfileBuckets, ReadsLengthsAndSortsThem) {
    TempDir dir;
    write_file(dir.path("long.hmm"), "NAME long\nLENG  200\n");
    write_file(dir.path("short.hmm"), "NAME short\nLENG  100\n");
    write_file(dir.path("broken.hmm"), "NAME broken\n");
    write_file(dir.path("readme.txt"), "LENG 5\n");
    const auto profiles = HMMProfiles::LoadProfilesFromDirectory(dir.path());
    ASSERT_EQ(profiles.size(), 2u);
    EXPECT_EQ(profiles[0].filename, "short.hmm");
    EXPECT_EQ(profiles[0].min_aa, 85);
    EXPECT_EQ(profiles[0].max_aa, 125);
    EXPECT_EQ(profiles[0].min_bp, 255);
    EXPECT_EQ(profiles[1].leng, 200);
}

TEST(ProfileBuckets, FiltersByName) {
    TempDir dir;
    write_file(dir.path("cas1.hmm"), "LENG 10\n");
    write_file(dir.path("cas9.hmm"), "LENG 20\n");
    EXPECT_EQ(HMMProfiles::LoadProfilesFromDirectory(dir.path(), "cas9").size(), 1u);
}

TEST(ProfileBuckets, MissingFolderGivesNoProfiles) {
    EXPECT_TRUE(HMMProfiles::LoadProfilesFromDirectory("/does/not/exist").empty());
}
