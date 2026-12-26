#ifndef MCAAT_UNIT_TEST_PROTOSPACER_FIXTURE_H_
#define MCAAT_UNIT_TEST_PROTOSPACER_FIXTURE_H_

#include "mcaat/graph/array_to_nodes.h"
#include "support/test_support.h"

/// An array and a phage that carries the third spacer.
struct ProtospacerFixture {
    ProtospacerFixture()
        : locus(200, 6, 600),
          phage(test_support::random_dna(301, 1500) + locus.spacers[2] + test_support::random_dna(302, 1500)),
          graph(reads()) {
        for (const auto& spacer : locus.spacers) spacer_nodes.push_back(SequenceToNodePath(spacer, graph.graph()));
        repeat_node = SequenceToNodePath(locus.repeat, graph.graph()).at(0);
    }

    std::vector<std::string> reads() const {
        auto result = test_support::tile_reads(locus.sequence);
        const auto phage_reads = test_support::tile_reads(phage);
        result.insert(result.end(), phage_reads.begin(), phage_reads.end());
        return result;
    }

    test_support::CrisprLocus locus;
    std::string phage;
    test_support::TestGraph graph;
    std::vector<std::vector<uint64_t>> spacer_nodes;
    uint64_t repeat_node = 0;
};

#endif  // MCAAT_UNIT_TEST_PROTOSPACER_FIXTURE_H_
