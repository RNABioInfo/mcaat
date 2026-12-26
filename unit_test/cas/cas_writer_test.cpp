#include "mcaat/cas/cas_writer.h"

#include <gtest/gtest.h>

#include "support/test_support.h"

using namespace test_support;

namespace {

CasCassette cassette_with_gene(size_t protein_length) {
    DetectedCasGene gene;
    gene.gene_family = "cas9";
    gene.amino_acids = std::string(protein_length, 'K');
    gene.distance_from_repeat = 127;
    gene.normalized_score = 0.82;
    CasCassette cassette;
    cassette.detected_type = "II-A";
    cassette.genes = {gene};
    return cassette;
}

}  // namespace

TEST(CasWriter, WritesSystemsWithGenes) {
    TempDir dir;
    CapturedOutput quiet;
    {
        CasWriter writer(dir.path());
        EXPECT_EQ(writer.Write({{"ACGTACGT", {CasCassette{}, cassette_with_gene(100)}}}), 1);
    }  // the file is complete once the writer is gone
    const std::string text = read_file(dir.path("CAS_Systems_1.txt"));
    for (const char* part : {"II-A", "cas9", "ACGTACGT", "0.82"})
        EXPECT_NE(text.find(part), std::string::npos) << part;
    EXPECT_NE(text.find(std::string(70, 'K') + "\n"), std::string::npos);
    EXPECT_EQ(text.find(std::string(71, 'K')), std::string::npos);
}

TEST(CasWriter, StartsANewFileAtTheLineLimit) {
    TempDir dir;
    CapturedOutput quiet;
    CasWriter writer(dir.path(), 30);
    std::vector<std::pair<std::string, std::vector<CasCassette>>> results(10, {"ACGT", {cassette_with_gene(200)}});
    EXPECT_EQ(writer.Write(results), 10);
    EXPECT_TRUE(fs::exists(dir.path("CAS_Systems_2.txt")));
}
