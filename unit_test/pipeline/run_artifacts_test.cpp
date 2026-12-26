#include "mcaat/pipeline/run_artifacts.h"

#include <gtest/gtest.h>

#include "support/test_support.h"

using namespace test_support;

TEST(RunArtifacts, RemovesWhatTheRunCreated) {
    TempDir dir;
    RunArtifacts artifacts;
    artifacts.create_directory(dir.path("graph"));
    artifacts.track_file(dir.path("cycles.txt"));
    write_file(dir.path("graph/a"), "x");
    write_file(dir.path("cycles.txt"), "x");
    artifacts.remove_created();
    EXPECT_FALSE(fs::exists(dir.path("graph")));
    EXPECT_FALSE(fs::exists(dir.path("cycles.txt")));
}

// F3: a graph folder that existed before the run was deleted.
TEST(RunArtifacts, KeepsFilesThatExistedBefore) {
    TempDir dir;
    write_file(dir.path("graph/mine"), "important");
    write_file(dir.path("cycles.txt"), "important");
    RunArtifacts artifacts;
    artifacts.create_directory(dir.path("graph"));
    artifacts.track_file(dir.path("cycles.txt"));
    write_file(dir.path("graph/new"), "x");
    artifacts.remove_created();
    EXPECT_EQ(read_file(dir.path("graph/mine")), "important");
    EXPECT_EQ(read_file(dir.path("cycles.txt")), "important");
    EXPECT_FALSE(fs::exists(dir.path("graph/new")));
}

TEST(RunArtifacts, DoesNothingWithoutRegistration) {
    TempDir dir;
    write_file(dir.path("file"), "x");
    RunArtifacts().remove_created();
    EXPECT_TRUE(fs::exists(dir.path("file")));
}

TEST(RunArtifacts, SecondCleanupIsHarmless) {
    TempDir dir;
    RunArtifacts artifacts;
    artifacts.create_directory(dir.path("graph"));
    artifacts.remove_created();
    write_file(dir.path("graph/later"), "x");
    artifacts.remove_created();
    EXPECT_TRUE(fs::exists(dir.path("graph/later")));
}
