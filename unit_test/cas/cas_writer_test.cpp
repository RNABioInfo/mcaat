#include "cas/cas_writer.h"

#include <filesystem>
#include <gtest/gtest.h>
#include <string>

#include "support/test_support.h"

namespace mcaat {

namespace fs = std::filesystem;

using namespace test_support;

namespace {

CasCassette CassetteWithGene(size_t protein_length) {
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
    const TempDir dir;
    const CapturedOutput quiet;
    {
        CasWriter writer(dir.Path());
        EXPECT_EQ(writer.Write({{"ACGTACGT", {CasCassette{}, CassetteWithGene(100)}}}), 1);
    }  // the file is complete once the writer is gone
    const std::string text = ReadFile(dir.Path("CAS_Systems_1.txt"));
    for (const char* part : {"II-A", "cas9", "ACGTACGT", "0.82"}) {
        EXPECT_NE(text.find(part), std::string::npos) << part;
    }
    EXPECT_NE(text.find(std::string(70, 'K') + "\n"), std::string::npos);
    EXPECT_EQ(text.find(std::string(71, 'K')), std::string::npos);
}

TEST(CasWriter, StartsANewFileAtTheLineLimit) {
    const TempDir dir;
    const CapturedOutput quiet;
    CasWriter writer(dir.Path(), 30);
    const ArrayCassettes results(10, {"ACGT", {CassetteWithGene(200)}});
    EXPECT_EQ(writer.Write(results), 10);
    EXPECT_TRUE(fs::exists(dir.Path("CAS_Systems_2.txt")));
}

}  // namespace mcaat
