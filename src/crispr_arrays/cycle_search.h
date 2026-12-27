#ifndef MCAAT_CRISPR_ARRAYS_CYCLE_SEARCH_H_
#define MCAAT_CRISPR_ARRAYS_CYCLE_SEARCH_H_

#include <cstddef>
#include <cstdint>
#include <vector>

#include "parallel_hashmap/phmap.h"
#include "sdbg/sdbg.h"

#include "config/settings.h"
#include "crispr_arrays/node_bitmap.h"
#include "graph/graph_types.h"

namespace mcaat {

/// A start node with this many cycles lies in a tangled region. All its cycles are dropped.
constexpr size_t kMaxCyclesPerStartNode = 500;

/// Enumerates the simple cycles through one start node with a depth-first search.
///
/// Every node keeps the path length at which it is still worth entering (its limit).
/// A node that led to no cycle is locked by a low limit. When a cycle is found, the limits of
/// the nodes that lead to it are raised again.
///
/// The search only reads the graph and the excluded nodes, so searches can run in parallel.
class CycleSearch {
  public:
    /// The cycles of one start node and what they depend on.
    struct Result {
        std::vector<NodePath> cycles;  ///< each in walking order from the start node

        /// The nodes this result depends on, with their limits.
        phmap::flat_hash_map<uint64_t, int> visited;

        /// True when one of the nodes was read, so excluding it can change the result.
        bool DependsOnAny(const phmap::flat_hash_set<uint64_t>& nodes) const;
    };

    /// Nodes in `excluded` are never entered.
    CycleSearch(const SDBG& sdbg, const Settings::CycleFinderSettings& settings,
                const NodeBitmap& excluded);

    /// Finds the cycles through start_node. The same cycle can occur several times. Returns no
    /// cycles when it finds kMaxCyclesPerStartNode. After 10 million steps it stops and returns
    /// the cycles found so far.
    Result Run(uint64_t start_node);

  private:
    /// One node of the current path.
    struct Level {
        NeighborList candidates;  ///< successors that were not entered yet
        int way_back;             ///< distance to the start node, max_length_ while unknown
    };

    enum class Step { kEntered, kExhausted, kTooManyCycles };

    void Reset(uint64_t start_node);
    void Enter(uint64_t node);
    Step EnterNextCandidate();
    void Leave();
    void RaiseLimits(uint64_t node, int way_back);
    int& LimitOf(uint64_t node);
    NeighborList SelectUsable(uint64_t node, const NeighborList& neighbors) const;
    void RecordUnfinishedLevels();

    const SDBG& sdbg_;
    const NodeBitmap& excluded_;
    const int max_length_;
    const size_t min_length_;

    uint64_t start_node_ = 0;
    uint64_t start_multiplicity_ = 0;
    NodePath path_;
    std::vector<Level> levels_;
    Result result_;
};

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_CYCLE_SEARCH_H_
