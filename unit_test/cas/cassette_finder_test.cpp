#include "cas/cassette_finder.h"

#include <algorithm>
#include <gtest/gtest.h>
#include <string>

#include "cas/cas_fixture.h"
#include "graph/graph_types.h"
#include "graph/sequence_to_path.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

TEST(CassetteFinder, ReportsWhyTheSearchStopped) {
    const CasCassette& cassette = CasDetection::Instance().downstream;
    EXPECT_FALSE(cassette.stop_reason_code.empty());
    EXPECT_GT(cassette.total_distance_bp, 0);
}

TEST(CassetteFinder, NodePathSpellsTheGene) {
    const CasLocus& locus = CasLocus::Instance();
    const DetectedCasGene& gene = CasDetection::Instance().downstream.genes.at(0);
    const std::string& genome = locus.sequence;
    // The path starts at the node that contains the start codon, up to k - 3 bases before
    // the gene, so compare with the gene and the 20 bases in front of it.
    const size_t gene_start = genome.find(locus.downstream_gene);
    ASSERT_NE(gene_start, std::string::npos);
    const NodePath expected = SequenceToNodePath(
        genome.substr(gene_start - 20, locus.downstream_gene.size() + 20), locus.graph->Graph());
    ASSERT_FALSE(gene.node_path.empty());
    EXPECT_NE(std::find(expected.begin(), expected.end(), gene.node_path.front()), expected.end());
}

TEST(CassetteFinder, FindsNothingAwayFromGenes) {
    const CasLocus& locus = CasLocus::Instance();
    const CapturedOutput quiet;
    const CasSearchParts parts;
    const CassetteFinder finder(parts.Context());
    // The last 300 bases of the genome contain no gene and end the graph.
    const NodePath tail = SequenceToNodePath(locus.sequence.substr(locus.sequence.size() - 300, 40),
                                             locus.graph->Graph());
    ASSERT_FALSE(tail.empty());
    EXPECT_TRUE(finder.DetectCassette(tail[0], SearchDirection::kDownstream).genes.empty());
}

}  // namespace mcaat
