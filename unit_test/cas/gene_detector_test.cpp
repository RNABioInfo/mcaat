#include "cas/gene_detector.h"

#include <gtest/gtest.h>
#include <string>
#include <vector>

#include "cas/hmm_profile.h"
#include "graph/graph_types.h"
#include "graph/sequence_to_path.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

namespace {

/// Reading frames of the planted cas1 gene, scored with one of the profiles of the locus.
std::vector<AminoAcidPathInfo> FindReadingFrames(const std::string& profile_name) {
    const CasLocus& locus = CasLocus::Instance();
    HmmProfile profile;
    EXPECT_TRUE(profile.LoadFromFile(locus.ProfilesDir() + "/" + profile_name));
    const uint64_t start =
        SequenceToNodePath(locus.downstream_gene.substr(0, kKmerSize), locus.graph->Graph()).at(0);
    return GeneDetector(locus.graph->Graph(), profile).BeamSearchAminoAcids(start, 50, 0);
}

}  // namespace

TEST(GeneDetector, TranslatesThePlantedGene) {
    const std::string& protein = CasLocus::Instance().downstream_protein;
    const std::vector<AminoAcidPathInfo> results = FindReadingFrames("cas1_II-A_1.hmm");
    ASSERT_FALSE(results.empty());
    EXPECT_EQ(results[0].amino_acids.substr(0, protein.size()), protein);
    EXPECT_GT(results[0].normalized_score, 1.0);
}

TEST(GeneDetector, WrongProfileDoesNotGiveACompleteHit) {
    for (const AminoAcidPathInfo& result : FindReadingFrames("cas9_II-A_1.hmm")) {
        EXPECT_LT(result.normalized_score, 1.0);
    }
}

}  // namespace mcaat
