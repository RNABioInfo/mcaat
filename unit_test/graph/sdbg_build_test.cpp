#include "mcaat/graph/sdbg_build.h"

#include <algorithm>

#include <gtest/gtest.h>

#include "mcaat/graph/array_to_nodes.h"
#include "support/test_support.h"

using namespace test_support;

TEST(SdbgBuild, GraphContainsEveryKmerOfBothStrands) {
    const std::string genome = random_dna(6, 500);
    TestGraph graph(tile_reads(genome));
    EXPECT_EQ(graph.graph().k(), 23u);
    // The last k-mer of a strand has no successor, so it is not an edge of the graph.
    const std::string inner = genome.substr(10, 460);
    EXPECT_EQ(SequenceToNodePath(inner, graph.graph()).size(), inner.size() - 22);
    EXPECT_EQ(SequenceToNodePath(reverse_complement(inner), graph.graph()).size(), inner.size() - 22);
}

// F1: the graph itself must not depend on the thread count.
TEST(SdbgBuild, GraphIsTheSameForEveryThreadCount) {
    const auto reads = tile_reads(random_dna(7, 1500));
    TestGraph one(reads, 1), four(reads, 4);
    ASSERT_EQ(one.graph().size(), four.graph().size());
    for (uint64_t node = 0; node < one.graph().size(); ++node) {
        ASSERT_EQ(one.graph().EdgeMultiplicity(node), four.graph().EdgeMultiplicity(node));
        ASSERT_EQ(one.graph().GetW(node), four.graph().GetW(node));
    }
}

// F9: MEGAHIT takes --host_mem in bytes; "2.000000" meant two bytes.
TEST(SdbgBuild, PassesMemoryLimitInBytes) {
    Settings settings = valid_settings("out");
    settings.ram = 2.0;
    settings.threads = 3;
    const auto arguments = SDBGBuild::Read2SdbgArguments(settings);
    const auto value_of = [&](const std::string& name) {
        return *std::next(std::find(arguments.begin(), arguments.end(), name));
    };
    EXPECT_EQ(value_of("--host_mem"), "2147483648");
    EXPECT_EQ(value_of("--num_cpu_threads"), "3");
}
