#ifndef MCAAT_PROTOSPACERS_PROTOSPACER_FINDER_H_
#define MCAAT_PROTOSPACERS_PROTOSPACER_FINDER_H_

#include <cstdint>
#include <map>
#include <set>
#include <vector>

#include "sdbg/sdbg.h"

#include "graph/graph_neighbors.h"
#include "graph/graph_types.h"

namespace mcaat {

/// First node of a repeat -> node paths of the spacers of its arrays.
using RepeatToSpacers = std::map<uint64_t, std::vector<NodePath>>;

/// First node of a spacer -> a set of nodes that belongs to this spacer.
using SpacerNodeSets = std::map<uint64_t, std::set<uint64_t>>;

/// First node of a spacer -> paths through this spacer.
using SpacerToPaths = std::map<uint64_t, std::vector<NodePath>>;

/// First node of a repeat -> the paths through each of its spacers.
using GroupedPaths = std::map<uint64_t, SpacerToPaths>;

/// The nodes in front of and behind each spacer that has both.
struct SpacerBoundaries {
    SpacerNodeSets entries;  ///< outside nodes that lead to any node of the spacer
    SpacerNodeSets exits;    ///< outside nodes that follow any node of the spacer
};

/// Finds spacers that also occur outside of their array: other sequence enters and leaves them.
class ProtospacerFinder {
  public:
    /// Collects the nodes of each spacer and its boundaries. The graph must outlive the finder.
    ProtospacerFinder(const SDBG& sdbg, const RepeatToSpacers& repeat_to_spacers);

    /// Boundaries of the spacers. A spacer without entry or exit is missing.
    const SpacerBoundaries& Boundaries() const { return boundaries_; }

    /// Longest paths through each spacer from an entry node to an exit node, without these two.
    /// From entry to exit there are at least min_steps steps and at most as many as the spacer has
    /// nodes. A returned path has one node less than steps.
    GroupedPaths FindProtospacerPaths(const SpacerNodeSets& entries, const SpacerNodeSets& exits,
                                      int min_steps) const;

  private:
    std::set<uint64_t> FindOuterNodes(const std::set<uint64_t>& spacer_nodes,
                                      Direction direction) const;
    SpacerBoundaries FindBoundaries() const;
    GroupedPaths GroupPaths(const std::map<NodePath, uint64_t>& path_to_spacer) const;

    const SDBG& sdbg_;
    SpacerNodeSets spacer_nodes_;
    std::map<uint64_t, uint64_t> spacer_to_repeat_;
    SpacerBoundaries boundaries_;
};

}  // namespace mcaat

#endif  // MCAAT_PROTOSPACERS_PROTOSPACER_FINDER_H_
