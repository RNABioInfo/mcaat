#include "crispr_arrays/array_file_reader.h"

#include <gtest/gtest.h>

#include "graph/graph_types.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

namespace {

class ArrayFileReaderTest : public testing::Test {
  protected:
    ArrayFileReaderTest() : locus_(3, 5), graph_(TileReads(locus_.sequence)) {}

    std::string ArrayText() const { return ArrayFileText(locus_.repeat, locus_.spacers); }

    CrisprLocus locus_;
    TestGraph graph_;
};

}  // namespace

TEST_F(ArrayFileReaderTest, ReadsArrayFiles) {
    TempDir dir;
    WriteFile(dir.Path("CRISPR_Arrays_1.txt"), ArrayText());
    WriteFile(dir.Path("notes.txt"), ArrayText());
    const std::vector<MappedArray> arrays = ReadMappedArraysFromFolder(dir.Path(), graph_.Graph());
    ASSERT_EQ(arrays.size(), 1u);
    EXPECT_EQ(arrays[0].repeat_sequence, locus_.repeat);
    EXPECT_EQ(arrays[0].repeat_path.size(), locus_.repeat.size() - (kKmerSize - 1));
    EXPECT_EQ(arrays[0].spacer_node_paths.size(), locus_.spacers.size());
}

TEST_F(ArrayFileReaderTest, KeepsArraysThatAreNotInTheGraph) {
    TempDir dir;
    WriteFile(dir.Path("arrays.txt"),
              ">Array_1\n" + RandomDna(999, 30) + "\n        no tab here\n" + ArrayText());
    const std::vector<MappedArray> arrays =
        ReadMappedArrays(dir.Path("arrays.txt"), graph_.Graph());
    ASSERT_EQ(arrays.size(), 2u);
    EXPECT_TRUE(arrays[0].repeat_path.empty());
    EXPECT_TRUE(arrays[0].spacer_node_paths.empty());
    EXPECT_EQ(arrays[1].repeat_sequence, locus_.repeat);
}

TEST_F(ArrayFileReaderTest, MissingInputGivesNoArrays) {
    EXPECT_TRUE(ReadMappedArrays("/does/not/exist", graph_.Graph()).empty());
    EXPECT_TRUE(ReadMappedArraysFromFolder("/does/not/exist", graph_.Graph()).empty());
}

}  // namespace mcaat
