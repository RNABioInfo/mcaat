#include "crispr_arrays/start_node_finder.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <iostream>
#include <limits>
#include <omp.h>

#include "parallel_hashmap/phmap.h"

#include "crispr_arrays/coverage_filter.h"
#include "crispr_arrays/node_bitmap.h"
#include "graph/graph_types.h"

namespace mcaat {

namespace {

constexpr int kNodesPerTask = 20000;
constexpr uint64_t kProgressInterval = 1000000;
constexpr uint64_t kBytesPerMegabyte = 1024 * 1024;
constexpr uint64_t kMegabytesPerGigabyte = 1024;

/// Tests whether a node lies on a short cycle. One forward and one backward search meet in the
/// middle, which visits far fewer nodes than one search over the full length.
/// NodeId is the smallest integer type that holds every node of the graph.
template <typename NodeId>
class CycleProbe {
  public:
    explicit CycleProbe(const SDBG& sdbg) : sdbg_(sdbg), forward_visited_(sdbg.size()) {}

    bool HasCycle(uint64_t start, int max_length) {
        Reset(start);
        const int rounds = max_length / 2 + 1;
        for (int round = 1; round <= rounds; ++round) {
            const bool is_last = round == rounds;
            Progress progress = ExpandForward(is_last);
            if (progress == Progress::kContinue) progress = ExpandBackward(is_last);
            if (progress != Progress::kContinue) return progress == Progress::kMet;
        }
        return false;
    }

  private:
    enum class Progress { kContinue, kMet, kExhausted };

    void Reset(uint64_t start) {
        start_ = start;
        start_multiplicity_ = sdbg_.EdgeMultiplicity(start);
        forward_visited_.Clear();
        forward_visited_.Insert(start);
        backward_visited_.clear();
        backward_visited_.insert(static_cast<NodeId>(start));
        forward_frontier_.assign(1, static_cast<NodeId>(start));
        backward_frontier_.assign(1, static_cast<NodeId>(start));
    }

    bool IsUsable(uint64_t node) const {
        return !IsTooRare(start_multiplicity_, sdbg_.EdgeMultiplicity(node));
    }

    /// Nodes found in the last round are never expanded, so they are not put on a frontier.
    Progress ExpandForward(bool is_last) {
        bool found_new = false;
        next_frontier_.clear();
        for (const NodeId node : forward_frontier_) {
            for (const uint64_t next : NeighborList::Outgoing(sdbg_, node)) {
                if (!IsUsable(next)) continue;
                if (next == start_ || backward_visited_.count(static_cast<NodeId>(next))) {
                    return Progress::kMet;
                }
                if (!forward_visited_.Insert(next)) continue;
                found_new = true;
                if (!is_last) next_frontier_.push_back(static_cast<NodeId>(next));
            }
        }
        if (!found_new) return Progress::kExhausted;
        if (!is_last) forward_frontier_.swap(next_frontier_);
        return Progress::kContinue;
    }

    Progress ExpandBackward(bool is_last) {
        next_frontier_.clear();
        for (const NodeId node : backward_frontier_) {
            for (const uint64_t previous : NeighborList::Incoming(sdbg_, node)) {
                if (!IsUsable(previous)) continue;
                if (forward_visited_.Contains(previous)) return Progress::kMet;
                if (!is_last && backward_visited_.insert(static_cast<NodeId>(previous)).second) {
                    next_frontier_.push_back(static_cast<NodeId>(previous));
                }
            }
        }
        backward_frontier_.swap(next_frontier_);
        return backward_frontier_.empty() ? Progress::kExhausted : Progress::kContinue;
    }

    const SDBG& sdbg_;
    uint64_t start_ = 0;
    uint64_t start_multiplicity_ = 0;
    NodeBitmap forward_visited_;
    phmap::flat_hash_set<NodeId> backward_visited_;
    std::vector<NodeId> forward_frontier_;
    std::vector<NodeId> backward_frontier_;
    std::vector<NodeId> next_frontier_;
};

bool HasSelfLoop(const SDBG& sdbg, uint64_t node) {
    const NeighborList incoming = NeighborList::Incoming(sdbg, node);
    return std::find(incoming.begin(), incoming.end(), node) != incoming.end();
}

bool IsBranchingAndFrequent(const SDBG& sdbg, uint64_t node, uint64_t min_multiplicity) {
    return sdbg.EdgeIndegree(node) >= 2 && sdbg.EdgeMultiplicity(node) > min_multiplicity &&
           !HasSelfLoop(sdbg, node);
}

/// Rounded-up log2 of the multiplicity.
int BucketOf(uint64_t multiplicity) {
    return static_cast<int>(std::ceil(std::log2(static_cast<double>(multiplicity))));
}

/// Counts one node and prints a line after every kProgressInterval nodes.
void ReportProgress(std::atomic<uint64_t>& scanned) {
    const uint64_t count = scanned.fetch_add(1, std::memory_order_relaxed) + 1;
    if (count % kProgressInterval == 0) {
        std::cout << "  ▸ Scanning: " << count / kProgressInterval << "M nodes..." << std::endl;
    }
}

/// The start nodes that each thread found, in one element per thread.
template <typename NodeId>
std::vector<StartNodeBuckets> ScanNodes(const SDBG& sdbg,
                                        const Settings::CycleFinderSettings& settings,
                                        int threads) {
    std::vector<StartNodeBuckets> buckets_per_thread(threads);
    // Reserved first, so that no probe with its large bitmap is copied.
    std::vector<CycleProbe<NodeId>> probes;
    probes.reserve(threads);
    for (int i = 0; i < threads; ++i) {
        probes.emplace_back(sdbg);
    }
    std::atomic<uint64_t> scanned(0);

    // The graph is only read here and the counter is atomic. Every thread uses its own probe and
    // fills its own buckets, so no lock is needed.
#pragma omp parallel for num_threads(threads) schedule(dynamic, kNodesPerTask)
    for (uint64_t node = 0; node < sdbg.size(); ++node) {
        if (!sdbg.IsValidEdge(node)) continue;
        ReportProgress(scanned);
        if (!IsBranchingAndFrequent(sdbg, node, settings.threshold_multiplicity)) continue;

        const int thread = omp_get_thread_num();
        if (probes[thread].HasCycle(node, settings.cycle_max_length)) {
            buckets_per_thread[thread][BucketOf(sdbg.EdgeMultiplicity(node))].push_back(node);
        }
    }
    return buckets_per_thread;
}

/// Threads finish in any order. Sorting keeps the results reproducible.
StartNodeBuckets MergeBuckets(const std::vector<StartNodeBuckets>& buckets_per_thread) {
    StartNodeBuckets merged;
    for (const StartNodeBuckets& buckets : buckets_per_thread) {
        for (const auto& [bucket, nodes] : buckets) {
            merged[bucket].insert(merged[bucket].end(), nodes.begin(), nodes.end());
        }
    }
    for (auto& [bucket, nodes] : merged) {
        std::sort(nodes.begin(), nodes.end());
    }
    return merged;
}

void PrintMemoryEstimate(uint64_t node_count, int threads) {
    const uint64_t bytes = NodeBitmap::WordCount(node_count) * sizeof(uint64_t);
    const uint64_t total_megabytes = bytes * threads / kBytesPerMegabyte;
    std::cout << "  ▸ Memory estimate: visited bitset " << threads << " threads x "
              << bytes / kBytesPerMegabyte << " MB = " << total_megabytes << " MB ("
              << total_megabytes / kMegabytesPerGigabyte << " GB)" << std::endl;
}

void PrintBuckets(const StartNodeBuckets& buckets) {
    size_t total = 0;
    for (const auto& [bucket, nodes] : buckets) {
        std::cout << "  ▸ Bucket mult×" << (1 << bucket) << " (log2=" << bucket
                  << "): " << nodes.size() << " nodes" << std::endl;
        total += nodes.size();
    }
    std::cout << "  ▸ Start nodes: " << total << std::endl;
}

}  // namespace

StartNodeBuckets FindStartNodes(const SDBG& sdbg, const Settings::CycleFinderSettings& settings,
                                int threads) {
    PrintMemoryEstimate(sdbg.size(), threads);
    const bool fits_32_bits = sdbg.size() <= std::numeric_limits<uint32_t>::max();
    StartNodeBuckets buckets =
        MergeBuckets(fits_32_bits ? ScanNodes<uint32_t>(sdbg, settings, threads)
                                  : ScanNodes<uint64_t>(sdbg, settings, threads));
    PrintBuckets(buckets);
    return buckets;
}

}  // namespace mcaat
