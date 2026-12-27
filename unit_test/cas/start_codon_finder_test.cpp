#include "cas/start_codon_finder.h"

#include <gtest/gtest.h>
#include <vector>

#include "sdbg/sdbg.h"

#include "cas/cas_fixture.h"
#include "graph/graph_types.h"
#include "support/test_support.h"

namespace mcaat {

using namespace test_support;

TEST(StartCodonFinder, GeneStartsAtThePlantedStartCodon) {
    const CasDetection& detection = CasDetection::Instance();
    EXPECT_EQ(detection.upstream.genes.at(0).amino_acids.front(), 'M');
    EXPECT_EQ(detection.downstream.genes.at(0).amino_acids.front(), 'M');
}

TEST(StartCodonFinder, DistanceIsMeasuredFromTheArray) {
    // 40 bases lie between the array and the gene. The node adds up to k.
    constexpr int kNodeLength = static_cast<int>(kKmerSize);
    const int distance = CasDetection::Instance().downstream.genes.at(0).distance_from_repeat;
    EXPECT_GE(distance, 40 - kNodeLength);
    EXPECT_LE(distance, 40 + kNodeLength);
}

TEST(StartCodonFinder, NeverEntersBlockedNodes) {
    const SDBG& graph = CasLocus::Instance().graph->Graph();
    const uint64_t array_end = CasDetection::Instance().downstream.repeat_node;
    std::vector<bool> blocked;
    const StartCodonFinder finder(graph, blocked);
    const auto search = [&] {
        return finder.FindStartCodonCandidates(array_end, 0, 500, 1000,
                                               SearchDirection::kDownstream);
    };
    ASSERT_GT(search().size(), 1u);
    blocked.assign(graph.size(), true);  // the finder sees changes of the caller's vector
    EXPECT_LE(search().size(), 1u);      // only the start itself is left
}

}  // namespace mcaat
