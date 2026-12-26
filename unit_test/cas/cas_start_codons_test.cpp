// Tests the start codon search of CasWorkflow (src/cas/cas_start_codons.cpp).
#include "cas/cas_fixture.h"

TEST(StartCodons, GeneStartsAtThePlantedStartCodon) {
    const auto& detection = CasDetection::instance();
    EXPECT_EQ(detection.upstream.genes.at(0).amino_acids.front(), 'M');
    EXPECT_EQ(detection.downstream.genes.at(0).amino_acids.front(), 'M');
}

TEST(StartCodons, DistanceIsMeasuredFromTheArray) {
    // 40 bases lie between the array and the gene. The node adds up to k = 23.
    const int distance = CasDetection::instance().downstream.genes.at(0).distance_from_repeat;
    EXPECT_GE(distance, 40 - 23);
    EXPECT_LE(distance, 40 + 23);
}
