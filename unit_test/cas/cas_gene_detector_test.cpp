#include "mcaat/cas/cas_gene_detector.h"

#include <gtest/gtest.h>

#include "mcaat/cas/cas_types.h"
#include "mcaat/graph/array_to_nodes.h"
#include "support/test_support.h"

using namespace test_support;

TEST(CasGeneDetector, TranslatesThePlantedGene) {
    CasLocus& locus = CasLocus::instance();
    Profile profile;
    ASSERT_TRUE(profile.LoadFromFile(locus.profiles_dir() + "/cas1_II-A_1.hmm"));
    const uint64_t start = SequenceToNodePath(locus.downstream_gene.substr(0, 23), locus.graph->graph()).at(0);

    CasGeneDetector detector(locus.graph->graph(), &profile);
    const auto results = detector.BeamSearchAminoAcids(start, 50, 3 * 300, 0, SearchDirection::DOWNSTREAM);
    ASSERT_FALSE(results.empty());
    std::string protein;
    for (const auto& amino_acid : results[0].amino_acids) protein += amino_acid;
    EXPECT_EQ(protein.substr(0, locus.downstream_protein.size()), locus.downstream_protein);
    EXPECT_GT(results[0].normalized_score, 1.0);
}

TEST(CasGeneDetector, WrongProfileDoesNotGiveACompleteHit) {
    CasLocus& locus = CasLocus::instance();
    Profile profile;
    ASSERT_TRUE(profile.LoadFromFile(locus.profiles_dir() + "/cas9_II-A_1.hmm"));
    const uint64_t start = SequenceToNodePath(locus.downstream_gene.substr(0, 23), locus.graph->graph()).at(0);
    CasGeneDetector detector(locus.graph->graph(), &profile);
    for (const auto& result : detector.BeamSearchAminoAcids(start, 50, 3 * 300, 0, SearchDirection::DOWNSTREAM))
        EXPECT_LT(result.normalized_score, 1.0);
}
