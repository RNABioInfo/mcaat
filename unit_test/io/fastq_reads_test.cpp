#include "io/fastq_reads.h"

#include <gtest/gtest.h>

#include "graph/graph_types.h"
#include "graph/sequence_to_path.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

namespace {

/// Graph of a random genome with one mapped read.
class FastqReadsTest : public testing::Test {
  protected:
    FastqReadsTest()
        : genome_(RandomDna(1, 600)),
          graph_(TileReads(genome_)),
          read_(genome_.substr(200, 80)),
          nodes_(SequenceToNodePath(read_, graph_.Graph())) {}

    /// Paths of the reads in one file, given the nodes of one cycle.
    std::vector<NodePath> MapFastaReads(const std::vector<std::string>& reads,
                                        const NodePath& cycle) {
        WriteFasta(dir_.Path("reads.fa"), reads);
        return MapReads(graph_.Graph(), dir_.Path("reads.fa"), std::nullopt, {cycle});
    }

    TempDir dir_;
    std::string genome_;
    TestGraph graph_;
    std::string read_;
    NodePath nodes_;
};

std::string FastqRecord(const std::string& name, const std::string& sequence) {
    return "@" + name + "\n" + sequence + "\n+\n" + std::string(sequence.size(), 'I') + "\n";
}

}  // namespace

TEST_F(FastqReadsTest, ReadsFastqRecordsInFileOrder) {
    const std::string other_read = genome_.substr(350, 90);
    const NodePath other_nodes = SequenceToNodePath(other_read, graph_.Graph());
    WriteFile(dir_.Path("r.fq"), FastqRecord("a", read_) + FastqRecord("b", other_read));
    EXPECT_EQ(MapReads(graph_.Graph(), dir_.Path("r.fq"), std::nullopt, {nodes_, other_nodes}),
              (std::vector<NodePath>{nodes_, other_nodes}));
}

TEST_F(FastqReadsTest, KeepsOnlyReadsThatTouchACycle) {
    ASSERT_EQ(nodes_.size(), read_.size() - (kKmerSize - 1));
    EXPECT_EQ(MapFastaReads({read_}, {nodes_.front()}), std::vector<NodePath>{nodes_});
    EXPECT_EQ(MapFastaReads({read_}, {nodes_.back()}), std::vector<NodePath>{nodes_});
    EXPECT_TRUE(MapFastaReads({read_}, {}).empty());
    EXPECT_TRUE(MapFastaReads({read_}, {nodes_[10]}).empty());
}

TEST_F(FastqReadsTest, SkipsReadsOfTwoKmersOrLess) {
    EXPECT_TRUE(MapFastaReads({read_.substr(0, 2 * kKmerSize)}, nodes_).empty());
    EXPECT_EQ(MapFastaReads({read_.substr(0, 2 * kKmerSize + 1)}, nodes_).size(), 1u);
}

TEST_F(FastqReadsTest, KeepsOneNodePerKmerForUnknownBases) {
    std::string damaged = read_;
    damaged[40] = 'N';
    const std::vector<NodePath> reads = MapFastaReads({damaged}, nodes_);
    ASSERT_EQ(reads.size(), 1u);
    EXPECT_EQ(reads[0].size(), nodes_.size());
}

TEST_F(FastqReadsTest, ReversesTheSecondFileOfAPair) {
    WriteFasta(dir_.Path("1.fa"), {read_});
    WriteFasta(dir_.Path("2.fa"), {ReverseComplement(read_)});
    const std::vector<NodePath> reads =
        MapReads(graph_.Graph(), dir_.Path("1.fa"), dir_.Path("2.fa"), {nodes_});
    EXPECT_EQ(reads, (std::vector<NodePath>{nodes_, nodes_}));
}

// Unknown bases are read as T, so only an N in place of a T gives the nodes of the read.
TEST_F(FastqReadsTest, KeepsUnknownBasesInTheSecondFileOfAPair) {
    const size_t position = read_.find('T', 30);
    ASSERT_LT(position, read_.size() - kKmerSize);
    std::string damaged = read_;
    damaged[position] = 'N';
    std::string damaged_mate = ReverseComplement(read_);
    damaged_mate[read_.size() - 1 - position] = 'N';
    WriteFasta(dir_.Path("1.fa"), {damaged});
    WriteFasta(dir_.Path("2.fa"), {damaged_mate});
    const std::vector<NodePath> reads =
        MapReads(graph_.Graph(), dir_.Path("1.fa"), dir_.Path("2.fa"), {nodes_});
    EXPECT_EQ(reads, (std::vector<NodePath>{nodes_, nodes_}));
}

}  // namespace mcaat
