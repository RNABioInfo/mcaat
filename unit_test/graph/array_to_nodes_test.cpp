#include "mcaat/graph/array_to_nodes.h"

#include <gtest/gtest.h>

#include "support/test_support.h"

using namespace test_support;

class ArrayToNodes : public testing::Test {
protected:
    static void SetUpTestSuite() {
        locus = new CrisprLocus(3, 5);
        graph = new TestGraph(tile_reads(locus->sequence));
    }
    static void TearDownTestSuite() {
        delete graph;
        delete locus;
    }
    static CrisprLocus* locus;
    static TestGraph* graph;
};
CrisprLocus* ArrayToNodes::locus = nullptr;
TestGraph* ArrayToNodes::graph = nullptr;

TEST_F(ArrayToNodes, EncodesBases) {
    EXPECT_EQ(EncodeBase('A'), 1);
    EXPECT_EQ(EncodeBase('c'), 2);
    EXPECT_EQ(EncodeBase('G'), 3);
    EXPECT_EQ(EncodeBase('t'), 4);
    EXPECT_EQ(EncodeBase('N'), 0);
}

TEST_F(ArrayToNodes, MapsEachKmerToOneNode) {
    const auto path = SequenceToNodePath(locus->spacers[0], graph->graph());
    ASSERT_EQ(path.size(), locus->spacers[0].size() - 22);
    for (size_t i = 0; i + 1 < path.size(); ++i) {
        uint64_t next[4];
        const int count = graph->graph().OutgoingEdges(path[i], next);
        EXPECT_NE(std::find(next, next + count, path[i + 1]), next + count) << "step " << i;
    }
}

TEST_F(ArrayToNodes, SkipsShortUnknownAndInvalidSequences) {
    EXPECT_TRUE(SequenceToNodePath("ACGT", graph->graph()).empty());
    EXPECT_TRUE(SequenceToNodePath(random_dna(999, 40), graph->graph()).empty());
    EXPECT_TRUE(SequenceToNodePath(std::string(30, 'N'), graph->graph()).empty());
}

TEST_F(ArrayToNodes, ReadsArrayFiles) {
    TempDir dir;
    write_file(dir.path("CRISPR_Arrays_1.txt"), array_file_text(locus->repeat, locus->spacers));
    write_file(dir.path("notes.txt"), array_file_text(locus->repeat, locus->spacers));
    const auto arrays = BuildFilteredArraysFromDir(dir.path(), graph->graph());
    ASSERT_EQ(arrays.size(), 1u);
    EXPECT_EQ(arrays[0].repeat_sequence, locus->repeat);
    EXPECT_EQ(arrays[0].repeat_path.size(), locus->repeat.size() - 22);
    EXPECT_EQ(arrays[0].spacer_node_paths.size(), locus->spacers.size());
}

TEST_F(ArrayToNodes, MissingInputGivesNoArrays) {
    EXPECT_TRUE(BuildFilteredArrays("/does/not/exist", graph->graph()).empty());
    EXPECT_TRUE(BuildFilteredArraysFromDir("/does/not/exist", graph->graph()).empty());
}
