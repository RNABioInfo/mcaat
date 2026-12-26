#include "mcaat/io/reads.h"

#include <gtest/gtest.h>

#include "mcaat/graph/array_to_nodes.h"
#include "support/test_support.h"

using namespace test_support;

TEST(Reads, ExtractsSequencesFromFastq) {
    TempDir dir;
    write_file(dir.path("r.fq"), "@a\nACGT\n+\nIIII\n@b\nTTGCA\n+\nIIIII\n");
    EXPECT_EQ(extract_sequences_from_fastq_file(dir.path("r.fq")), (std::vector<std::string>{"ACGT", "TTGCA"}));
}

TEST(Reads, ReverseComplementsInPlace) {
    std::string sequence = "AACGTN";
    reverse_pair_ends_sequence(sequence);
    EXPECT_EQ(sequence, "NACGTT");
}

TEST(Reads, KeepsOnlyReadsThatTouchACycle) {
    const std::string genome = random_dna(1, 600);
    TestGraph graph(tile_reads(genome));
    const std::string read = genome.substr(100, 80);
    const auto nodes = SequenceToNodePath(read, graph.graph());
    ASSERT_EQ(nodes.size(), read.size() - 22);

    EXPECT_EQ(get_read_from_sequence(graph.graph(), {nodes.front()}, read), nodes);
    EXPECT_EQ(get_read_from_sequence(graph.graph(), {nodes.back()}, read), nodes);
    EXPECT_TRUE(get_read_from_sequence(graph.graph(), {}, read).empty());
    EXPECT_TRUE(get_read_from_sequence(graph.graph(), {nodes.front()}, read.substr(0, 46)).empty());
}

TEST(Reads, ReversesTheSecondFileOfAPair) {
    const std::string genome = random_dna(2, 600);
    TestGraph graph(tile_reads(genome));
    TempDir dir;
    const std::string read = genome.substr(200, 80);
    write_fasta(dir.path("1.fa"), {read});
    write_fasta(dir.path("2.fa"), {reverse_complement(read)});
    const auto nodes = SequenceToNodePath(read, graph.graph());
    const auto reads = get_reads(graph.graph(), dir.path("1.fa"), dir.path("2.fa"), {nodes});
    EXPECT_EQ(reads, (std::vector<std::vector<uint64_t>>{nodes, nodes}));
}
