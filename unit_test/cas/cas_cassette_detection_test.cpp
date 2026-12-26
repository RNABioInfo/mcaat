// Tests CasWorkflow::DetectCassette (src/cas/cas_cassette_detection.cpp).
#include <algorithm>

#include "cas/cas_fixture.h"

TEST(CassetteDetection, ReportsWhyTheSearchStopped) {
    const auto& cassette = CasDetection::instance().downstream;
    EXPECT_FALSE(cassette.stop_reason_code.empty());
    EXPECT_GT(cassette.total_distance_bp, 0);
}

TEST(CassetteDetection, NodePathSpellsTheGene) {
    auto& locus = test_support::CasLocus::instance();
    const auto& gene = CasDetection::instance().downstream.genes.at(0);
    const std::string& genome = locus.sequence;
    // The path starts at the node that contains the start codon, up to k - 3 bases before
    // the gene, so compare with the gene and the 20 bases in front of it.
    const size_t gene_start = genome.find(locus.downstream_gene);
    ASSERT_NE(gene_start, std::string::npos);
    const auto expected =
        SequenceToNodePath(genome.substr(gene_start - 20, locus.downstream_gene.size() + 20), locus.graph->graph());
    ASSERT_FALSE(gene.node_path.empty());
    EXPECT_NE(std::find(expected.begin(), expected.end(), gene.node_path.front()), expected.end());
}

TEST(CassetteDetection, FindsNothingAwayFromGenes) {
    auto& locus = test_support::CasLocus::instance();
    test_support::CapturedOutput quiet;
    CasWorkflow workflow(locus.graph->graph(), locus.profiles_dir(), locus.rules_csv());
    // The last 300 bases of the genome contain no gene and end the graph.
    const auto tail = SequenceToNodePath(locus.sequence.substr(locus.sequence.size() - 300, 40), locus.graph->graph());
    ASSERT_FALSE(tail.empty());
    EXPECT_TRUE(workflow.DetectCassette(tail[0], SearchDirection::DOWNSTREAM).genes.empty());
}
