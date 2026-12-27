#ifndef MCAAT_PROTOSPACERS_PROTOSPACER_FIXTURE_H_
#define MCAAT_PROTOSPACERS_PROTOSPACER_FIXTURE_H_

#include <cstdint>
#include <string>
#include <vector>

#include "graph/graph_types.h"
#include "graph/sequence_to_path.h"
#include "protospacers/protospacer_finder.h"
#include "support/test_support.h"

namespace mcaat {

/// An array and a phage that carries the third spacer, with the graph of both.
struct ProtospacerFixture {
    /// Builds the sequences and their graph.
    ProtospacerFixture()
        : locus(200, 6, 600),
          phage(test_support::RandomDna(301, 1500) + locus.spacers[2] +
                test_support::RandomDna(302, 1500)),
          graph(Reads()) {
        for (const std::string& spacer : locus.spacers) {
            spacer_paths.push_back(SequenceToNodePath(spacer, graph.Graph()));
        }
        repeat_node = SequenceToNodePath(locus.repeat, graph.Graph()).at(0);
    }

    /// Reads of the array and the phage.
    std::vector<std::string> Reads() const {
        std::vector<std::string> reads = test_support::TileReads(locus.sequence);
        const std::vector<std::string> phage_reads = test_support::TileReads(phage);
        reads.insert(reads.end(), phage_reads.begin(), phage_reads.end());
        return reads;
    }

    /// The array in the form that ProtospacerFinder expects.
    RepeatToSpacers Spacers() const { return {{repeat_node, spacer_paths}}; }

    test_support::CrisprLocus locus;     ///< the array
    std::string phage;                   ///< contains the third spacer
    test_support::TestGraph graph;       ///< graph of both sequences
    std::vector<NodePath> spacer_paths;  ///< one path per spacer
    uint64_t repeat_node = 0;            ///< first node of the repeat
};

}  // namespace mcaat

#endif  // MCAAT_PROTOSPACERS_PROTOSPACER_FIXTURE_H_
