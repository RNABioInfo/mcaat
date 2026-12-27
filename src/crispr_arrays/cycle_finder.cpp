#include "crispr_arrays/cycle_finder.h"

#include <algorithm>
#include <fstream>
#include <iostream>
#include <malloc.h>
#include <stdexcept>
#include <utility>

#include "parallel_hashmap/phmap.h"

#include "crispr_arrays/graph_pruning.h"
#include "crispr_arrays/start_node_finder.h"
#include "graph/sequence_to_path.h"

namespace mcaat {

namespace {

/// Start nodes searched per thread before the results are committed.
constexpr size_t kSearchesPerThread = 8;

std::vector<uint64_t> SortedKeys(const CycleMap& cycles) {
    std::vector<uint64_t> keys;
    keys.reserve(cycles.size());
    for (const auto& [start_node, group] : cycles) {
        keys.push_back(start_node);
    }
    std::sort(keys.begin(), keys.end());
    return keys;
}

}  // namespace

CycleFinder::CycleFinder(const Settings& settings, SDBG& sdbg)
    : settings_(settings),
      sdbg_(sdbg),
      threads_(static_cast<int>(std::max<size_t>(1, settings.threads))),
      excluded_(0) {}

CycleMap CycleFinder::Run() {
    PruneGraph();

    const Settings::CycleFinderSettings& search = settings_.cycle_finder_settings;
    std::cout << "  ▸ Params: max-len=" << search.cycle_max_length
              << "  min-len=" << search.cycle_min_length << "  threads=" << settings_.threads
              << std::endl;
    const StartNodeBuckets buckets = FindStartNodes(sdbg_, search, threads_);

    // Allocated after the start node search has released its own bitmaps.
    excluded_ = NodeBitmap(sdbg_.size());
    for (const auto& [bucket, start_nodes] : buckets) {
        const size_t count_before = cycle_count_;
        SearchBucket(start_nodes);
        malloc_trim(0);
        std::cout << "  ▸ Bucket log2=" << bucket << ": " << start_nodes.size() << " nodes, "
                  << cycle_count_ - count_before << " cycles (total " << cycle_count_ << ")"
                  << std::endl;
    }
    std::cout << "  ▸ Total: " << cycle_count_ << " cycles across " << cycles_.size()
              << " start nodes" << std::endl;

    WriteCycles(settings_.output_folder + "/" + kCyclesFileName);
    return std::move(cycles_);
}

void CycleFinder::PruneGraph() {
    const std::vector<uint64_t> tips = CollectTips(sdbg_, threads_);
    std::cout << "  ▸ Graph: " << sdbg_.size() << " nodes, tips: " << tips.size() << std::endl;

    // Nodes seen once are mostly read errors. In a rare genome they can be real.
    if (settings_.cycle_finder_settings.low_abundance) {
        std::cout << "  ▸ Pre-filter: off (low-abundance mode)" << std::endl;
    } else {
        std::cout << "  ▸ Pre-filter: removed " << RemoveLowMultiplicityNodes(sdbg_)
                  << " low-multiplicity edges" << std::endl;
    }

    RemoveTips(sdbg_, tips);
    std::cout << "  ▸ After tip pruning: " << CountValidNodes(sdbg_) << " valid edges, "
              << CollectTips(sdbg_, threads_).size() << " tips remain" << std::endl;
}

/// Finds the cycles of one bucket of start nodes.
///
/// The cycles found depend on the order of the start nodes, because each result excludes its
/// nodes from later searches. The order is therefore fixed: ascending node id. Threads search a
/// batch ahead with the nodes excluded at the start of the batch. The results are then committed
/// in order, and a search that read a node excluded meanwhile is repeated. So every committed
/// result is exactly what a single thread would have found.
void CycleFinder::SearchBucket(const std::vector<uint64_t>& start_nodes) {
    excluded_.Clear();
    next_start_node_ = 0;
    while (next_start_node_ < start_nodes.size()) {
        const std::vector<uint64_t> batch = TakeNextBatch(start_nodes);
        CommitBatch(batch, SearchBatch(batch));
    }
}

/// The next start nodes that are not excluded. May be empty at the end of the bucket.
std::vector<uint64_t> CycleFinder::TakeNextBatch(const std::vector<uint64_t>& start_nodes) {
    const size_t batch_size = threads_ == 1 ? 1 : threads_ * kSearchesPerThread;
    std::vector<uint64_t> batch;
    while (next_start_node_ < start_nodes.size() && batch.size() < batch_size) {
        const uint64_t start_node = start_nodes[next_start_node_++];
        if (!excluded_.Contains(start_node)) batch.push_back(start_node);
    }
    return batch;
}

std::vector<CycleSearch::Result> CycleFinder::SearchBatch(
    const std::vector<uint64_t>& batch) const {
    std::vector<CycleSearch::Result> results(batch.size());
    // The graph and the excluded nodes are only read here. Each thread writes its own slot.
#pragma omp parallel for num_threads(threads_) schedule(dynamic, 1) if (batch.size() > 1)
    for (size_t i = 0; i < batch.size(); ++i) {
        results[i] = Search(batch[i]);
    }
    return results;
}

void CycleFinder::CommitBatch(const std::vector<uint64_t>& batch,
                              std::vector<CycleSearch::Result> results) {
    phmap::flat_hash_set<uint64_t> newly_excluded;
    for (size_t i = 0; i < batch.size(); ++i) {
        if (excluded_.Contains(batch[i])) continue;
        if (results[i].DependsOnAny(newly_excluded)) results[i] = Search(batch[i]);

        std::vector<NodePath>& cycles = results[i].cycles;
        if (cycles.empty()) continue;
        const std::vector<uint64_t> added = ExcludeNodes(cycles);
        newly_excluded.insert(added.begin(), added.end());
        cycle_count_ += cycles.size();
        cycles_[batch[i]] = std::move(cycles);
    }
}

/// Excludes the nodes of the cycles from later searches. Returns the ones that were not excluded
/// before.
std::vector<uint64_t> CycleFinder::ExcludeNodes(const std::vector<NodePath>& cycles) {
    std::vector<uint64_t> added;
    for (const NodePath& cycle : cycles) {
        for (const uint64_t node : cycle) {
            if (excluded_.Insert(node)) added.push_back(node);
        }
    }
    return added;
}

CycleSearch::Result CycleFinder::Search(uint64_t start_node) const {
    return CycleSearch(sdbg_, settings_.cycle_finder_settings, excluded_).Run(start_node);
}

/// Writes one cycle per line as space-separated k-mers, ordered by start node.
void CycleFinder::WriteCycles(const std::string& path) const {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Cannot write cycles to: " + path);
    for (const uint64_t start_node : SortedKeys(cycles_)) {
        for (const NodePath& cycle : cycles_.at(start_node)) {
            for (size_t i = 0; i < cycle.size(); ++i) {
                out << (i > 0 ? " " : "") << NodePathToSequence({cycle[i]}, sdbg_);
            }
            out << "\n";
        }
    }
    std::cout << "  ▸ Cycles saved: " << path << std::endl;
}

}  // namespace mcaat
