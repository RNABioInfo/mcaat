#include "mcaat/protospacer_detection/phage_curator.h"

#include <gtest/gtest.h>

#include "protospacer_detection/protospacer_fixture.h"

using namespace test_support;

// F6: each step appended the first base of the k-mer instead of the last one.
TEST(PhageCurator, ReconstructsTheSequenceOfAPath) {
    ProtospacerFixture data;
    PhageCurator curator(data.graph.graph());
    const std::string sequence = data.phage.substr(100, 200);
    curator.ReconstructPaths({SequenceToNodePath(sequence, data.graph.graph()), {}});
    ASSERT_EQ(curator.reconstructed_sequences.size(), 1u);
    EXPECT_EQ(curator.reconstructed_sequences[0], sequence);
}

TEST(PhageCurator, WritesFasta) {
    ProtospacerFixture data;
    PhageCurator curator(data.graph.graph());
    curator.reconstructed_sequences = {"ACGT", "GGTT"};
    TempDir dir;
    curator.WriteSequencesToFasta(dir.path("s.fa"));
    EXPECT_EQ(read_file(dir.path("s.fa")), ">sequence_1\nACGT\n>sequence_2\nGGTT\n");
}

TEST(PhageCurator, BeamSearchFollowsTheOnlyPath) {
    ProtospacerFixture data;
    PhageCurator curator(data.graph.graph());
    const auto nodes = SequenceToNodePath(data.phage.substr(100, 80), data.graph.graph());
    const auto paths = curator.BeamSearchPathsAvoiding(nodes[0], 20, 20, {}, 10, 1, 1000);
    ASSERT_EQ(paths.size(), 1u);
    EXPECT_EQ(paths[0], std::vector<uint64_t>(nodes.begin(), nodes.begin() + 21));
}

TEST(PhageCurator, BeamSearchAvoidsForbiddenNodes) {
    ProtospacerFixture data;
    PhageCurator curator(data.graph.graph());
    const auto nodes = SequenceToNodePath(data.phage.substr(100, 80), data.graph.graph());
    EXPECT_TRUE(curator.BeamSearchPathsAvoiding(nodes[0], 20, 20, {nodes[10]}, 10, 1, 1000).empty());
}
