#ifndef MCAAT_CRISPR_ARRAYS_CYCLE_FINDER_H_
#define MCAAT_CRISPR_ARRAYS_CYCLE_FINDER_H_

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "sdbg/sdbg.h"

#include "config/settings.h"
#include "crispr_arrays/cycle_search.h"
#include "crispr_arrays/node_bitmap.h"
#include "graph/graph_types.h"

namespace mcaat {

/// Name of the file with the cycles in the output folder.
constexpr char kCyclesFileName[] = "cycles.txt";

/// Finds the cycles that CRISPR arrays form in the graph.
///
/// The same graph and settings give the same cycles for every thread count.
///
/// Limits:
/// - Only cycles with more than cycle_min_length and at most cycle_max_length nodes are found.
/// - Start nodes need a multiplicity above threshold_multiplicity.
/// - A start node with kMaxCyclesPerStartNode cycles loses all of them, so large arrays can be
///   missed.
class CycleFinder {
  public:
    /// Keeps references to both arguments.
    CycleFinder(const Settings& settings, SDBG& sdbg);

    /// Runs the search and writes `<output_folder>/cycles.txt`. Invalidates nodes of the graph, so
    /// load the graph again before a second search.
    /// Throws std::runtime_error when the file cannot be written.
    CycleMap Run();

  private:
    void PruneGraph();
    void SearchBucket(const std::vector<uint64_t>& start_nodes);
    std::vector<uint64_t> TakeNextBatch(const std::vector<uint64_t>& start_nodes);
    std::vector<CycleSearch::Result> SearchBatch(const std::vector<uint64_t>& batch) const;
    void CommitBatch(const std::vector<uint64_t>& batch, std::vector<CycleSearch::Result> results);
    std::vector<uint64_t> ExcludeNodes(const std::vector<NodePath>& cycles);
    CycleSearch::Result Search(uint64_t start_node) const;
    void WriteCycles(const std::string& path) const;

    const Settings& settings_;
    SDBG& sdbg_;
    const int threads_;

    /// Nodes of the cycles found in the current bucket. Written only between parallel sections.
    NodeBitmap excluded_;
    size_t next_start_node_ = 0;  ///< position in the current bucket
    CycleMap cycles_;
    size_t cycle_count_ = 0;
};

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_CYCLE_FINDER_H_
