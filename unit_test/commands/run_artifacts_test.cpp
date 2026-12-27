#include "commands/run_artifacts.h"

#include <filesystem>
#include <gtest/gtest.h>

#include "support/test_support.h"

namespace mcaat {

namespace fs = std::filesystem;

using namespace test_support;

TEST(RunArtifacts, RemovesWhatTheRunCreated) {
    const TempDir dir;
    RunArtifacts artifacts;
    artifacts.CreateDirectory(dir.Path("graph"));
    artifacts.TrackFile(dir.Path("cycles.txt"));
    WriteFile(dir.Path("graph/a"), "x");
    WriteFile(dir.Path("cycles.txt"), "x");
    artifacts.RemoveCreated();
    EXPECT_FALSE(fs::exists(dir.Path("graph")));
    EXPECT_FALSE(fs::exists(dir.Path("cycles.txt")));
}

// F3: a graph folder that existed before the run was deleted.
TEST(RunArtifacts, KeepsFilesThatExistedBefore) {
    const TempDir dir;
    WriteFile(dir.Path("graph/mine"), "important");
    WriteFile(dir.Path("cycles.txt"), "important");
    RunArtifacts artifacts;
    artifacts.CreateDirectory(dir.Path("graph"));
    artifacts.TrackFile(dir.Path("cycles.txt"));
    WriteFile(dir.Path("graph/new"), "x");
    artifacts.RemoveCreated();
    EXPECT_EQ(ReadFile(dir.Path("graph/mine")), "important");
    EXPECT_EQ(ReadFile(dir.Path("cycles.txt")), "important");
    EXPECT_FALSE(fs::exists(dir.Path("graph/new")));
}

TEST(RunArtifacts, DoesNothingWithoutRegistration) {
    const TempDir dir;
    WriteFile(dir.Path("file"), "x");
    RunArtifacts().RemoveCreated();
    EXPECT_TRUE(fs::exists(dir.Path("file")));
}

TEST(RunArtifacts, SecondCleanupIsHarmless) {
    const TempDir dir;
    RunArtifacts artifacts;
    artifacts.CreateDirectory(dir.Path("graph"));
    artifacts.RemoveCreated();
    WriteFile(dir.Path("graph/later"), "x");
    artifacts.RemoveCreated();
    EXPECT_TRUE(fs::exists(dir.Path("graph/later")));
}

}  // namespace mcaat
