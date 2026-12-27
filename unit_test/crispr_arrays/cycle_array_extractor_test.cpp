#include "crispr_arrays/cycle_array_extractor.h"

#include <gtest/gtest.h>
#include <stdexcept>

#include "graph/graph_types.h"
#include "graph/sequence_to_path.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

TEST(CycleArrayExtractor, ListsRepeatAndSpacersOfAnArray) {
    CrisprLocus locus(70, 5);
    TestGraph graph(TileReads(locus.sequence));
    std::vector<NodePath> group;
    for (const std::string& spacer : locus.spacers) {
        group.push_back(SequenceToNodePath(
            locus.repeat + spacer + locus.repeat.substr(0, kKmerSize - 1), graph.Graph()));
    }
    const uint64_t start = group[0][0];
    const CycleMap cycles = {{start, group}};

    const CycleArrayExtractor::Result result =
        CycleArrayExtractor(graph.Graph(), cycles).ExtractArrays();
    ASSERT_EQ(result.spacers_by_repeat.size(), 1u);
    EXPECT_EQ(result.spacer_count, 5);
    EXPECT_NE(result.spacers_by_repeat.begin()->first.find(locus.repeat.substr(0, 28)),
              std::string::npos);
}

TEST(CycleArrayExtractor, IgnoresGroupsWithFewerThanTwoCycles) {
    TestGraph graph(TileReads(RandomDna(71, 500)));
    const CycleMap cycles = {{5, {{5, 6, 7}}}};
    const CycleArrayExtractor::Result result =
        CycleArrayExtractor(graph.Graph(), cycles).ExtractArrays();
    EXPECT_TRUE(result.spacers_by_repeat.empty());
    EXPECT_EQ(result.spacer_count, 0);
}

TEST(CycleArrayExtractor, ReportsAFileThatCannotBeWritten) {
    TestGraph graph(TileReads(RandomDna(72, 500)));
    const CycleMap cycles;
    const CycleArrayExtractor extractor(graph.Graph(), cycles);
    EXPECT_THROW(extractor.WriteToFile("/does/not/exist/arrays.txt"), std::runtime_error);
}

}  // namespace mcaat
