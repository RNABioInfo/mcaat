#include "mcaat/crispr_array/filters.h"

#include <stdexcept>

#include <gtest/gtest.h>

#include "mcaat/graph/array_to_nodes.h"
#include "support/test_support.h"

using namespace test_support;

using Cycles = std::unordered_map<uint64_t, std::vector<std::vector<uint64_t>>>;

TEST(Filters, ListsRepeatAndSpacersOfAnArray) {
    CrisprLocus locus(70, 5);
    TestGraph graph(tile_reads(locus.sequence));
    std::vector<std::vector<uint64_t>> group;
    for (const auto& spacer : locus.spacers)
        group.push_back(SequenceToNodePath(locus.repeat + spacer + locus.repeat.substr(0, 22), graph.graph()));
    const uint64_t start = group[0][0];
    Cycles cycles = {{start, group}};

    Filters filters(graph.graph(), cycles);
    int count = 0;
    const auto arrays = filters.ListArrays(count);
    ASSERT_EQ(arrays.size(), 1u);
    EXPECT_EQ(count, 5);
    EXPECT_NE(arrays.begin()->first.find(locus.repeat.substr(0, 28)), std::string::npos);
}

TEST(Filters, IgnoresGroupsWithFewerThanTwoCycles) {
    TestGraph graph(tile_reads(random_dna(71, 500)));
    Cycles cycles = {{5, {{5, 6, 7}}}};
    Filters filters(graph.graph(), cycles);
    int count = 0;
    EXPECT_TRUE(filters.ListArrays(count).empty());
    EXPECT_EQ(count, 0);
}

TEST(Filters, ReportsAFileThatCannotBeWritten) {
    TestGraph graph(tile_reads(random_dna(72, 500)));
    Cycles cycles;
    Filters filters(graph.graph(), cycles);
    EXPECT_THROW(filters.WriteToFile("/does/not/exist/arrays.txt"), std::runtime_error);
}
