#include "cas/gene_finder.h"

#include <gtest/gtest.h>
#include <string>

#include "cas/cas_fixture.h"
#include "graph/graph_types.h"
#include "graph/sequence_to_path.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

namespace {

class GeneFinderTest : public testing::Test {
  protected:
    /// A gene that ends right in front of the downstream gene.
    DetectedCasGene GeneBefore() const {
        const std::string& genome = locus_.sequence;
        const size_t start = genome.find(locus_.downstream_gene) - 60;
        DetectedCasGene gene;
        gene.start_node =
            SequenceToNodePath(genome.substr(start, kKmerSize), locus_.graph->Graph()).at(0);
        gene.gene_length = 50;
        gene.distance_from_repeat = 1000;
        return gene;
    }

    const CapturedOutput quiet_;
    const CasLocus& locus_ = CasLocus::Instance();
    const CasSearchParts parts_;
    const GeneFinder finder_{parts_.Context()};
};

}  // namespace

TEST_F(GeneFinderTest, FirstGeneIsTheOneNextToTheArray) {
    const CasCassette& expected = CasDetection::Instance().downstream;
    const FirstGeneResult found =
        finder_.FindFirstGene(expected.repeat_node, SearchDirection::kDownstream);
    EXPECT_TRUE(finder_.IsAccepted(found.gene));
    EXPECT_EQ(found.gene.gene_family, "cas1");
    EXPECT_EQ(found.source_profile_index, parts_.library.Families().at("cas1").at(0));
}

TEST_F(GeneFinderTest, GuidedSearchTestsOnlyTheExpectedFamilies) {
    const DetectedCasGene previous = GeneBefore();
    const SearchOrigin origin{previous, SearchDirection::kDownstream};
    const DetectedCasGene found = finder_.FindGuided(origin, {"cas1"});
    EXPECT_EQ(found.amino_acids, locus_.downstream_protein);
    EXPECT_GT(found.distance_from_repeat, previous.distance_from_repeat);
    EXPECT_FALSE(finder_.IsAccepted(finder_.FindGuided(origin, {"cas9"})));
    EXPECT_FALSE(finder_.IsAccepted(finder_.FindGuided(origin, {})));
}

TEST_F(GeneFinderTest, ExploratorySearchSkipsDetectedFamilies) {
    const DetectedCasGene previous = GeneBefore();
    const SearchOrigin origin{previous, SearchDirection::kDownstream};
    const DetectedCasGene found = finder_.FindExploratory(origin, {"cas9"});
    EXPECT_EQ(found.gene_family, "cas1");
    EXPECT_TRUE(found.is_putative);
    EXPECT_FALSE(finder_.IsAccepted(finder_.FindExploratory(origin, {"cas1"})));
}

TEST_F(GeneFinderTest, DefaultGeneIsNotAccepted) {
    EXPECT_FALSE(finder_.IsAccepted(DetectedCasGene{}));
}

}  // namespace mcaat
