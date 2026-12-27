#ifndef MCAAT_PROTOSPACERS_PHAGE_CURATOR_H_
#define MCAAT_PROTOSPACERS_PHAGE_CURATOR_H_

#include <cstddef>
#include <cstdint>
#include <functional>
#include <iosfwd>
#include <set>
#include <string>
#include <vector>

#include "sdbg/sdbg.h"

#include "graph/graph_neighbors.h"
#include "graph/graph_types.h"
#include "protospacers/protospacer_finder.h"

namespace mcaat {

/// Closed range of node multiplicities.
struct MultiplicityRange {
    double min;  ///< lowest accepted value
    double max;  ///< highest accepted value

    /// True when the value is in the range.
    bool Contains(double multiplicity) const { return multiplicity >= min && multiplicity <= max; }
};

/// Limits of a beam search. A step is one node after the start node.
struct BeamSearchOptions {
    int min_steps;                   ///< fewest steps of a finished path
    int max_steps;                   ///< most steps of a path
    int beam_width;                  ///< number of open paths to keep; 0 keeps all
    MultiplicityRange multiplicity;  ///< accepted for the start node and all other nodes
};

/// Extends protospacers in both directions to excerpts of the phage genome.
class PhageCurator {
  public:
    /// Makes all nodes of the graph valid, including those that were invalid right after loading.
    /// The graph must outlive the curator.
    PhageCurator(SDBG& sdbg, const GroupedPaths& grouped_paths,
                 const RepeatToSpacers& repeat_to_spacers);

    /// Follows the most abundant paths from start that avoid the forbidden nodes. A path ends at
    /// the first branch or dead end where its length is in the range of the options, or at
    /// max_steps. Backward paths also begin with start.
    std::vector<NodePath> FindBeamPaths(uint64_t start, Direction direction,
                                        const std::set<uint64_t>& forbidden,
                                        const BeamSearchOptions& options) const;

    /// Appends one FASTA record of at most max_total_bp for each protospacer that can be extended
    /// on both sides and to more than 500 bases. Each step takes the most abundant node. A file
    /// that cannot be opened is only reported to stderr.
    void WriteContiguousExcerpts(int max_total_bp, const std::string& filename) const;

    /// Like WriteContiguousExcerpts(), but takes the best combination of the paths that a beam
    /// search finds on both sides. The length limit is in nodes. No command uses it yet.
    void WriteQualityExcerpts(int max_length, const std::string& filename, int beam_width) const;

  private:
    using ExcerptFinder = std::function<NodePath(const NodePath& spacer)>;

    int WriteExcerpts(std::ostream& out, const SpacerToPaths& spacers,
                      const ExcerptFinder& find_excerpt) const;
    NodePath FindContiguousExcerpt(const NodePath& spacer, int max_total_bp) const;
    NodePath FindQualityExcerpt(const NodePath& spacer, int max_length, int beam_width) const;
    NodePath ExtendGreedily(uint64_t start, const NodePath& spacer, Direction direction,
                            int max_steps) const;
    uint64_t FindBestExtension(uint64_t node, Direction direction,
                               const std::set<uint64_t>& visited,
                               const MultiplicityRange& accepted) const;
    MultiplicityRange AcceptedMultiplicities(uint64_t node) const;
    double MeanMultiplicity(const NodePath& path) const;
    size_t CountBases(size_t node_count) const { return node_count + sdbg_.k() - 1; }

    const SDBG& sdbg_;
    GroupedPaths grouped_paths_;
    std::set<uint64_t> spacer_nodes_;
};

}  // namespace mcaat

#endif  // MCAAT_PROTOSPACERS_PHAGE_CURATOR_H_
