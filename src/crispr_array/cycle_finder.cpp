#include "mcaat/crispr_array/cycle_finder.h"
#include "mcaat/crispr_array/filters.h"
#include "mcaat/config/settings.h"
#include <algorithm>
#include <stdexcept>
#include <fstream>
#include <stack>

// Parallel hashmap for better performance in DLS
#include <parallel_hashmap/phmap.h>

/**
 * @file cycle_finder.cpp
 * @brief Implementation of functions for cycle detection and analysis in a sequence graph.
 * - Checking if any incoming edge of a node is not equal to the node itself.
 * - Performing a background check on a neighbor node to determine if it meets certain criteria.
 * - Getting the outgoing edges of a node that pass the background check.
 * - Retrieving the incoming edges of a node that pass the background check.
 * - Finding cycles in the graph.
 * - Performing a depth-limited search to determine if a path exists between two nodes within a certain depth.
 * - Collecting tips (nodes with no outgoing edges) in the graph.
 * - Performing recursive reduction to invalidate edges.
 * - Invalidating nodes with edge multiplicity of one.
 * - Chunking start nodes based on their multiplicity for parallel processing.
 * - Finding all cycles in the graph by iterating over chunked start nodes and utilizing parallel processing.
 */


namespace {

// A neighbour this many times rarer than the reference node is treated as noise.
constexpr uint64_t MAX_MULTIPLICITY_RATIO = 500;

// Start nodes searched per thread before results are committed.
constexpr size_t SEARCHES_PER_THREAD = 8;

/// True when the neighbour is too rare. Multiplicity 0 is always too rare;
/// it occurs once low-multiplicity edges are kept (low-abundance mode).
bool IsTooRare(uint64_t reference_multiplicity, uint64_t neighbor_multiplicity) {
    return neighbor_multiplicity == 0 ||
           reference_multiplicity / neighbor_multiplicity > MAX_MULTIPLICITY_RATIO;
}

}  // namespace

/**
 * @brief Checks if any incoming edge of a node is not equal to the node itself.
 */
bool CycleFinder::_IncomingNotEqualToCurrentNode(uint64_t node, size_t edge_indegree) {
    uint64_t incomings[edge_indegree];
    this->settings.sdbg->IncomingEdges(node, incomings);
    for (const auto& incoming : incomings)
        if (node==incoming)
            return true;
    return false;
}
/**
 * @brief Performs a background check on a neighbor node to determine if it meets certain criteria.
 */
bool CycleFinder::_BackgroundCheck(uint64_t original_node, size_t repeat_multiplicity, uint64_t neighbor_node) {
    auto neighbor_node_multiplicity = this->settings.sdbg->EdgeMultiplicity(neighbor_node);
    // Read only while searches run, so no lock is needed.
    if (IsVisited(neighbor_node)) {
        return false;
    }
    if (IsTooRare(repeat_multiplicity, neighbor_node_multiplicity)) {
        return false;
    }
    if (original_node == neighbor_node) {
        return false;
    }
    return true; 
}


/**
 * @brief Gets the outgoing edges of a node that pass the background check.
 */
void CycleFinder::_GetOutgoings(uint64_t node, SmallNodeSet& outgoings_set, size_t repeat_multiplicity) {
   
    int edge_outdegree = this->settings.sdbg->EdgeOutdegree(node);
    if (edge_outdegree == 0 || !this->settings.sdbg->IsValidEdge(node)) {
        return;
    }
     uint64_t outgoings[edge_outdegree];
    int flag = this->settings.sdbg->OutgoingEdges(node, outgoings);
    if(flag!=-1)    
        for (const auto& outgoing : outgoings)
            if (this->_BackgroundCheck(node, repeat_multiplicity, outgoing) && this->settings.sdbg->IsValidEdge(outgoing))
                outgoings_set.insert(outgoing);
    
    
}
/**
 * @brief Retrieves the incoming edges of a node that pass the background check.
 */
void CycleFinder::_GetIncomings(uint64_t node, SmallNodeSet& incomings_set, size_t repeat_multiplicity) {
  
    int edge_indegree = this->settings.sdbg->EdgeIndegree(node);
    if (edge_indegree == 0 || !this->settings.sdbg->IsValidEdge(node)) {
        return;
    }
    uint64_t incomings[edge_indegree];
    int flag = this->settings.sdbg->IncomingEdges(node, incomings);
    if (flag!=-1)
        for (const auto& incoming : incomings)
            if (this->_BackgroundCheck(node, repeat_multiplicity, incoming) && this->settings.sdbg->IsValidEdge(incoming))
                incomings_set.insert(incoming);
}
// ## START: HELPER FUNCTIONS FOR DLS ##
/**
 * @brief Gets the outgoing edges of a node that pass the background check.
 */
void CycleFinder::_GetOutgoings(uint64_t node, SmallNodeSet& outgoings_set) {
   
    int edge_outdegree = this->settings.sdbg->EdgeOutdegree(node);
    if (edge_outdegree == 0 || !this->settings.sdbg->IsValidEdge(node)) {
        return;
    }
    uint64_t outgoings[edge_outdegree];
    int flag = this->settings.sdbg->OutgoingEdges(node, outgoings);
    if(flag!=-1)
        for (const auto& outgoing : outgoings)
            if (this->settings.sdbg->IsValidEdge(outgoing) && outgoing != node && !IsTooRare(this->settings.sdbg->EdgeMultiplicity(node), this->settings.sdbg->EdgeMultiplicity(outgoing)))
                outgoings_set.insert(outgoing);
    
    
}
/**
 * @brief Retrieves the incoming edges of a node that pass the background check.
 */
void CycleFinder::_GetIncomings(uint64_t node, SmallNodeSet& incomings_set) {
  
    int edge_indegree = this->settings.sdbg->EdgeIndegree(node);
    if (edge_indegree == 0 || !this->settings.sdbg->IsValidEdge(node)) {
        return;
    }
    uint64_t incomings[edge_indegree];
    int flag = this->settings.sdbg->IncomingEdges(node, incomings);
    if (flag!=-1)
        for (const auto& incoming : incomings)
            if (this->settings.sdbg->IsValidEdge(incoming) && incoming != node && !IsTooRare(this->settings.sdbg->EdgeMultiplicity(node), this->settings.sdbg->EdgeMultiplicity(incoming)))
                incomings_set.insert(incoming);
}
// ## END: HELPER FUNCTIONS FOR DLS ##

/**
 * @brief Finds the cycles in the graph using settings configuration.
 * 
 * @param settings The application Settings containing SDBG pointer and cycle finder configuration.
 */
CycleFinder::CycleFinder(Settings& settings)
    : settings(settings), cluster_bounds(500) {
    // Ensure settings.sdbg is valid; this should be set by caller before constructing CycleFinder
    if (this->settings.sdbg == nullptr) {
        throw std::runtime_error("CycleFinder requires settings.sdbg to be set to a valid SDBG instance");
    }
    this->FindApproximateCRISPRArrays();
}

vector<vector<uint64_t>> CycleFinder::FindCycle(uint64_t start_node, vector<uint64_t>& path, phmap::flat_hash_map<uint64_t,int>& lock, vector<SmallNodeSet>& stack, 
                                        vector<int>& backtrack_lengths) {
    int counter = 0;
    uint64_t current_node = start_node;
    vector<vector<uint64_t>> cycles;
    int steps_counter = 0;

    while (!stack.empty()) {
        steps_counter += 1;
        if (steps_counter > 10000000) {
            break;
        }
        
        SmallNodeSet neighbors = stack.back();
        bool flag = true;
        for (auto neighbor : neighbors) {
            current_node = neighbor;
            if (current_node == start_node ) {
                backtrack_lengths.back() = 1;
                if (path.size() > static_cast<size_t>(this->settings.cycle_finder_settings.cycle_min_length)) {
                    cycles.push_back(path);
                    counter += 1;
                    if (counter >= this->cluster_bounds) {
                        cycles.clear();
                        flag=false;
                    }
                }
            } 
            else if (static_cast<int>(path.size()) < lock.try_emplace(neighbor, this->settings.cycle_finder_settings.cycle_max_length).first->second) {
                neighbors.erase(neighbor);
                path.push_back(neighbor);
                backtrack_lengths.push_back(this->settings.cycle_finder_settings.cycle_max_length);
                lock[neighbor] = path.size();
                stack.back().erase(neighbor);
                SmallNodeSet outgoings;
                this->_GetOutgoings(neighbor, outgoings, this->settings.sdbg->EdgeMultiplicity(start_node));
                stack.push_back(outgoings);
                flag = false;
                break;
            }
        }
        if (flag) {
            stack.pop_back();
            uint64_t v = path.back();
            path.pop_back();
            int backtrack_length = backtrack_lengths.back();
            backtrack_lengths.pop_back();

            if (!backtrack_lengths.empty()) {
                backtrack_lengths.back() = min(backtrack_lengths.back(), backtrack_length);
            }
            if (backtrack_length < this->settings.cycle_finder_settings.cycle_max_length) {
                vector<pair<int, uint64_t>> relax_stack;
                relax_stack.push_back(make_pair(backtrack_length, v));

                phmap::flat_hash_set<uint64_t> path_set(path.begin(), path.end());

                while (!relax_stack.empty()) {
                    int bl = relax_stack.back().first;
                    uint64_t u = relax_stack.back().second;
                    relax_stack.pop_back();
                    if (lock.try_emplace(u, this->settings.cycle_finder_settings.cycle_max_length).first->second < this->settings.cycle_finder_settings.cycle_max_length - bl + 1) {
                        lock[u] = this->settings.cycle_finder_settings.cycle_max_length - bl + 1;
                        SmallNodeSet incomings;
                        this->_GetIncomings(u, incomings, this->settings.sdbg->EdgeMultiplicity(start_node));
                        for (auto w : incomings)
                            if (path_set.find(w) == path_set.end())
                                relax_stack.push_back(make_pair(bl + 1, w));
                    }
                }
            }
        }
    }

    return cycles;
}

/**
 * @brief Searches the cycles through one start node. Does not change shared state.
 */
CycleFinder::CycleSearch CycleFinder::SearchCycles(uint64_t start_node) {
    // A marked start node is rejected as its own successor, so no cycle can close.
    if (IsVisited(start_node)) return {};

    CycleSearch search;
    vector<uint64_t> path;
    vector<SmallNodeSet> stack;
    vector<int> backtrack_lengths;
    path.push_back(start_node);
    search.touched[start_node] = 0;
    SmallNodeSet outgoings;
    this->_GetOutgoings(start_node, outgoings, this->settings.sdbg->EdgeMultiplicity(start_node));
    stack.push_back(outgoings);
    backtrack_lengths.push_back(this->settings.cycle_finder_settings.cycle_max_length);
    search.cycles = FindCycle(start_node, path, search.touched, stack, backtrack_lengths);

    // Nodes left on the stack when the step limit ends a search were read as well.
    for (const auto& level : stack)
        for (uint8_t i = 0; i < level.count; ++i)
            search.touched.try_emplace(level.nodes[i], 0);
    return search;
}

/**
 * @brief Marks the nodes of the cycles so that later searches in the bucket skip them.
 */
void CycleFinder::MarkVisited(const vector<vector<uint64_t>>& cycles,
                              phmap::flat_hash_set<uint64_t>& newly_visited) {
    for (const auto& cycle : cycles)
        for (uint64_t node : cycle) {
            uint64_t& word = visited[node >> 6];
            const uint64_t mask = 1ULL << (node & 63);
            if ((word & mask) == 0) {
                word |= mask;
                newly_visited.insert(node);
            }
        }
}

/**
 * @brief Finds the cycles of one bucket. The result does not depend on the thread count.
 *
 * Which cycles are found depends on the order of the start nodes, because each
 * result marks nodes that later searches must avoid. The order is therefore fixed:
 * ascending node id. Threads search a batch ahead against the marks known at the
 * start of the batch. Results are then committed in order. A search that read a
 * node marked earlier in the same batch is repeated, so every committed result is
 * exactly what a single thread would have found.
 */
size_t CycleFinder::FindCyclesInBucket(const vector<uint64_t>& start_nodes) {
    std::fill(visited.begin(), visited.end(), 0);
    const int threads = static_cast<int>(std::max<size_t>(1, this->settings.threads));
    const size_t batch_size = threads == 1 ? 1 : static_cast<size_t>(threads) * SEARCHES_PER_THREAD;
    size_t cycle_count = 0;

    vector<uint64_t> batch;
    vector<CycleSearch> searches;
    phmap::flat_hash_set<uint64_t> newly_visited;

    size_t next = 0;
    while (next < start_nodes.size()) {
        batch.clear();
        for (; next < start_nodes.size() && batch.size() < batch_size; ++next)
            if (!IsVisited(start_nodes[next])) batch.push_back(start_nodes[next]);

        searches.clear();
        searches.resize(batch.size());
        // Shared data (graph, visited) is only read here. Each thread writes its own slot.
        #pragma omp parallel for num_threads(threads) schedule(dynamic, 1) if (batch.size() > 1)
        for (size_t i = 0; i < batch.size(); ++i)
            searches[i] = this->SearchCycles(batch[i]);

        newly_visited.clear();
        for (size_t i = 0; i < batch.size(); ++i) {
            if (IsVisited(batch[i])) continue;
            CycleSearch& search = searches[i];
            if (search.DependsOn(newly_visited)) search = this->SearchCycles(batch[i]);
            if (search.cycles.empty()) continue;
            MarkVisited(search.cycles, newly_visited);
            cycle_count += search.cycles.size();
            this->results[batch[i]] = std::move(search.cycles);
        }
    }
    return cycle_count;
}

bool CycleFinder::CycleSearch::DependsOn(const phmap::flat_hash_set<uint64_t>& nodes) const {
    if (nodes.size() < touched.size()) {
        for (uint64_t node : nodes)
            if (touched.count(node)) return true;
        return false;
    }
    for (const auto& entry : touched)
        if (nodes.count(entry.first)) return true;
    return false;
}

/**
 * @brief Performs a depth-limited search to determine if a path exists between two nodes within a certain depth.
 * Optimized using megahit's graph traversal patterns.
 */
bool CycleFinder::DepthLevelSearch(uint64_t start, uint64_t target, int limit, int& reached_depth) {
    struct StackEntry {
        uint64_t node;
        int depth;
    };

    static thread_local std::vector<StackEntry> dls_stack_pool;
    dls_stack_pool.clear();
    if (dls_stack_pool.capacity() == 0)
        dls_stack_pool.reserve(64);
    auto& dls_stack = dls_stack_pool;

    // Reuse per_thread_visited (allocated before ChunkStartNodes — no extra memory).
    // Dirty list clears only touched words: O(visited/64) per call, not O(N).
    const int tid = omp_get_thread_num();
    auto& vis_bits  = per_thread_visited[tid];
    auto& vis_dirty = per_thread_dirty[tid];
    for (uint32_t w : vis_dirty) vis_bits[w] = 0ULL;
    vis_dirty.clear();
    auto vis_test = [&](uint64_t n) -> bool { return (vis_bits[n >> 6] >> (n & 63)) & 1ULL; };
    auto vis_mark = [&](uint64_t n) {
        uint32_t w = static_cast<uint32_t>(n >> 6);
        vis_bits[w] |= 1ULL << (n & 63);
        vis_dirty.push_back(w);
    };

    // Cache values for faster comparison
    const uint64_t target_node = target;
    const uint64_t start_node = start;

    dls_stack.push_back({start_node, 0});
    reached_depth = 0;

    while (!dls_stack.empty()) {
        StackEntry current = dls_stack.back();
        dls_stack.pop_back();
        uint64_t v = current.node;
        int depth = current.depth;

        // Check if the current node is valid
        if (!this->settings.sdbg->IsValidEdge(v)) {
            continue;
        }

        // Update reached depth
        reached_depth = depth;

        // Get neighbors using SDBG API directly (megahit's pattern) - moved up for better branch prediction
        // Use megahit's efficient zero-degree check for early termination
        if (__builtin_expect(this->settings.sdbg->EdgeOutdegreeZero(v), 0)) {
            continue;
        }
        
        int outdegree = this->settings.sdbg->EdgeOutdegree(v);

        // Use fixed-size array for neighbors (megahit's pattern)
        uint64_t neighbors[MAX_EDGE_COUNT];
        int flag = this->settings.sdbg->OutgoingEdges(v, neighbors);

        if (__builtin_expect(flag == -1, 0)) {
            continue;
        }

        // Prefetch neighbors for better cache performance
        __builtin_prefetch(&neighbors[0], 0, 1);

        // Exceeded depth limit - check after we know we have neighbors
        if (__builtin_expect(depth >= limit, 0)) {
            continue;
        }

        // Process all neighbors to maintain correctness (removed faulty simple path optimization)
        // Process neighbors in forward order (SIMD-friendly pattern from megahit)
        // Unroll loop for small outdegrees to reduce overhead
            // Unrolled loop for common case (de Bruijn graph max degree = 4)
            for (int i = 0; i < outdegree; ++i) {
                uint64_t neighbor = neighbors[i];
                if (!this->settings.sdbg->IsValidEdge(neighbor)) {
                    continue;
                }
                // Multiplicity pruning: skip paths into low-coverage branches
                if (IsTooRare(this->settings.sdbg->EdgeMultiplicity(start_node),
                              this->settings.sdbg->EdgeMultiplicity(neighbor))) {
                    continue;
                }
                // Cycle found: start_node is reachable from itself
                if (neighbor == start_node) {
                    return true;
                }
                if (!vis_test(neighbor)) {
                    vis_mark(neighbor);
                    dls_stack.push_back({neighbor, depth + 1});
                }
            }
    }

    return false;
}


/**
 * @brief Bidirectional BFS to determine if a cycle through `start` exists within `limit` hops.
 * Expands a forward frontier (outgoing edges) and a backward frontier (incoming edges)
 * simultaneously. A cycle is confirmed when the two frontiers share a node, or when the
 * forward frontier reaches `start` itself.
 * Memory: O(b^(limit/2)) visited nodes total vs O(b^limit) for the DLS.
 */
bool CycleFinder::BidirectionalBFS(uint64_t start, int limit) {
    const int tid = omp_get_thread_num();
    auto& fwd_bits = per_thread_visited[tid];
    auto& fwd_dirty = per_thread_dirty[tid];

    // Dirty indices address bitmap words, not nodes.
    // Fall back to full reset if word indices exceed 32 bits.
    const bool track_dirty = fwd_bits.empty() ||
        static_cast<uint64_t>(fwd_bits.size() - 1) <= UINT32_MAX;

    if (track_dirty) {
        for (uint32_t w : fwd_dirty) fwd_bits[w] = 0ULL;
    } else {
        std::fill(fwd_bits.begin(), fwd_bits.end(), 0ULL);
    }
    fwd_dirty.clear();

    auto fwd_test = [&](uint64_t node) -> bool {
        return (fwd_bits[node >> 6] >> (node & 63)) & 1ULL;
    };

    auto fwd_mark = [&](uint64_t node) {
        const uint64_t w = node >> 6;
        auto& word = fwd_bits[w];

        // Record each touched word exactly once.
        if (track_dirty && word == 0ULL)
            fwd_dirty.push_back(static_cast<uint32_t>(w));

        word |= 1ULL << (node & 63);
    };

    // Dispatch once per call; SDBG API calls remain 64-bit.
    auto search = [&](auto id_tag) -> bool {
        using NodeId = decltype(id_tag);

        static thread_local phmap::flat_hash_set<NodeId> bwd_visited;
        static thread_local std::vector<NodeId> fwd_frontier;
        static thread_local std::vector<NodeId> bwd_frontier;
        static thread_local std::vector<NodeId> next_frontier;

        bwd_visited.clear();
        fwd_frontier.clear();
        bwd_frontier.clear();
        next_frontier.clear();

        const auto start_multiplicity =
            settings.sdbg->EdgeMultiplicity(start);

        fwd_mark(start);
        bwd_visited.insert(static_cast<NodeId>(start));
        fwd_frontier.push_back(static_cast<NodeId>(start));
        bwd_frontier.push_back(static_cast<NodeId>(start));

        uint64_t neighbors[MAX_EDGE_COUNT];

        // Preserve the original search bounds and return values.
        const int half = limit / 2 + 1;

        for (int depth = 0; depth < half; ++depth) {
            const bool last_round = depth == half - 1;
            bool found_new_forward = false;
            next_frontier.clear();

            for (NodeId stored_v : fwd_frontier) {
                const uint64_t v = stored_v;
                if (!settings.sdbg->IsValidEdge(v)) continue;
                if (settings.sdbg->EdgeOutdegreeZero(v)) continue;

                const int degree =
                    settings.sdbg->OutgoingEdges(v, neighbors);

                for (int i = 0; i < degree; ++i) {
                    const uint64_t nb = neighbors[i];
                    if (!settings.sdbg->IsValidEdge(nb)) continue;

                    const auto multiplicity =
                        settings.sdbg->EdgeMultiplicity(nb);

                    if (IsTooRare(start_multiplicity, multiplicity))
                        continue;

                    if (nb == start ||
                        bwd_visited.count(static_cast<NodeId>(nb)))
                        return true;

                    if (!fwd_test(nb)) {
                        fwd_mark(nb);
                        found_new_forward = true;

                        // Final forward discoveries need visited bits
                        // for intersection checks, but no new frontier.
                        if (!last_round)
                            next_frontier.push_back(
                                static_cast<NodeId>(nb));
                    }
                }
            }

            if (!found_new_forward) return false;
            if (!last_round)
                fwd_frontier.swap(next_frontier);

            next_frontier.clear();

            for (NodeId stored_v : bwd_frontier) {
                const uint64_t v = stored_v;
                if (!settings.sdbg->IsValidEdge(v)) continue;
                if (settings.sdbg->EdgeIndegreeZero(v)) continue;

                const int degree =
                    settings.sdbg->IncomingEdges(v, neighbors);

                for (int i = 0; i < degree; ++i) {
                    const uint64_t nb = neighbors[i];
                    if (!settings.sdbg->IsValidEdge(nb)) continue;

                    const auto multiplicity =
                        settings.sdbg->EdgeMultiplicity(nb);

                    if (IsTooRare(start_multiplicity, multiplicity))
                        continue;

                    if (fwd_test(nb)) return true;

                    // Final backward discoveries are never queried or
                    // expanded afterward, so only check intersections.
                    if (!last_round &&
                        bwd_visited.insert(
                            static_cast<NodeId>(nb)).second) {
                        next_frontier.push_back(
                            static_cast<NodeId>(nb));
                    }
                }
            }

            if (last_round) return false;

            bwd_frontier.swap(next_frontier);
            if (bwd_frontier.empty()) return false;
        }

        return false;
    };

    const uint64_t node_count = settings.sdbg->size();
    if (node_count != 0 && node_count - 1 <= UINT32_MAX)
        return search(uint32_t{0});

    return search(uint64_t{0});
}

vector<uint64_t> CycleFinder::CollectTips() {
    size_t n = this->settings.sdbg->size();
    int threads = static_cast<int>(this->settings.threads);
    vector<vector<uint64_t>> local_tips(threads);

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        #pragma omp for schedule(static)
        for (uint64_t node = 0; node < n; node++) {
            if (this->settings.sdbg->EdgeOutdegree(node) == 0 && this->settings.sdbg->IsValidEdge(node)) {
                local_tips[tid].push_back(node);
            }
        }
    }

    // Merge results while keeping memory usage minimal
    size_t total = 0;
    for (auto &v : local_tips) total += v.size();
    vector<uint64_t> tips;
    tips.reserve(total);
    for (auto &v : local_tips) {
        tips.insert(tips.end(), v.begin(), v.end());
    }
    return tips;
} 

void CycleFinder::RecursiveReduction(uint64_t tip) {
    std::stack<uint64_t> work;
    work.push(tip);
    while (!work.empty()) {
        uint64_t node = work.top();
        work.pop();
        if (this->settings.sdbg->EdgeOutdegree(node) > 0)
            continue;
        if (!this->settings.sdbg->IsValidEdge(node))
            continue;
        SmallNodeSet parents;
        this->_GetIncomings(node, parents);
        this->settings.sdbg->SetInvalidEdge(node);
        for (uint64_t parent : parents)
            if (this->settings.sdbg->IsValidEdge(parent))
                work.push(parent);
    }
}
void CycleFinder::InvalidateMultiplicityOneNodes() {
    uint64_t invalidated = 0;
    #pragma omp parallel for reduction(+:invalidated)
    for (uint64_t node = 0; node < this->settings.sdbg->size(); node++) {
        if (this->settings.sdbg->EdgeMultiplicity(node) <=1) {
            this->settings.sdbg->SetInvalidEdge(node);
            invalidated += 1;
        }
    }
    std::cout << "  ▸ Pre-filter: removed " << invalidated << " low-multiplicity edges" << std::endl;
}

/**
 * @brief Chunks the start nodes based on their multiplicity for parallel processing.
 */
size_t CycleFinder::ChunkStartNodes(map<int, vector<uint64_t>, greater<int>>& start_nodes_chunked) {
    const int chunk_size = 20000;
    size_t n = this->settings.sdbg->size();
    int threads = static_cast<int>(this->settings.threads);

    // Per-thread chunk collectors to avoid global critical regions
    vector<unordered_map<int, vector<uint64_t>>> local_chunks(threads);
    std::atomic<uint64_t> loaded(0);

    #pragma omp parallel num_threads(threads)
    {
        int tid = omp_get_thread_num();
        #pragma omp for schedule(dynamic, chunk_size)
        for (uint64_t node = 0; node < n; node++) {
            if(!this->settings.sdbg->IsValidEdge(node)) continue;
            size_t edge_indegree = this->settings.sdbg->EdgeIndegree(node);
            uint64_t my_loaded = loaded.fetch_add(1, std::memory_order_relaxed) + 1;
            if (my_loaded % 1000000 == 0) std::cout << "  ▸ Scanning: " << (my_loaded / 1000000) << "M nodes..." << std::endl;
            if (edge_indegree >= 2 && this->settings.sdbg->EdgeMultiplicity(node) > this->settings.cycle_finder_settings.threshold_multiplicity)
            {
                if(this->_IncomingNotEqualToCurrentNode(node, edge_indegree)) continue;
                int reached_depth = 0;

                bool dls = this->BidirectionalBFS(node, this->settings.cycle_finder_settings.cycle_max_length);
                if(!dls) continue;
                int log2_mult = static_cast<int>(ceil(log2(double(this->settings.sdbg->EdgeMultiplicity(node)))));
                local_chunks[tid][log2_mult].push_back(node);
            }
        }
    }

    // Merge local chunks into the shared map (serial merge to avoid contention)
    for (int t = 0; t < threads; ++t) {
        for (auto &entry : local_chunks[t]) {
            auto &vec = start_nodes_chunked[entry.first];
            vec.insert(vec.end(), entry.second.begin(), entry.second.end());
        }
    }
    // Threads finish in any order. A fixed order keeps the results reproducible.
    for (auto &entry : start_nodes_chunked)
        std::sort(entry.second.begin(), entry.second.end());

   //writeStartNodesToFile(start_nodes_chunked, "start_nodes.txt");
    size_t sum_of_all_quantities_in_all_chunks = 0;
    for (const auto& [key, value] : start_nodes_chunked) {
        std::cout << "  ▸ Bucket mult\u00d7" << (1 << key) << " (log2=" << key << "): " << value.size() << " nodes" << std::endl;
        sum_of_all_quantities_in_all_chunks += value.size();
    }
    return sum_of_all_quantities_in_all_chunks;
} 


/**
 * @brief Finds all cycles in the graph by iterating over chunked start nodes and utilizing parallel processing.
 */
int CycleFinder::FindApproximateCRISPRArrays()
 {
    
    vector<uint64_t> tips = this->CollectTips();
    std::cout << "  ▸ Graph: " << this->settings.sdbg->size() << " nodes, tips: " << tips.size() << std::endl;
    
    // Edges seen once are mostly read errors. Low-abundance mode keeps them, because
    // in a rare genome they can be real.
    if (this->settings.cycle_finder_settings.low_abundance)
        std::cout << "  ▸ Pre-filter: off (low-abundance mode)" << std::endl;
    else
        this->InvalidateMultiplicityOneNodes();
    for ( uint64_t tip : tips) {
        this->RecursiveReduction(tip);
    }
    uint64_t valid_edges = 0;
    #pragma omp parallel for reduction(+:valid_edges)
    for (uint64_t node = 0; node < this->settings.sdbg->size(); node++) {
        if (this->settings.sdbg->IsValidEdge(node)) {
            valid_edges += 1;
        }
    }

    tips = this->CollectTips();
    std::cout << "  ▸ After tip pruning: " << valid_edges << " valid edges, " << tips.size() << " tips remain" << std::endl;
    // struct mallinfo mem_info = mallinfo(); // deprecated
    // size_t graph_mem_info = mem_info.uordblks; // unused
    int cumulative = 0;
    std::cout << "  ▸ Params: max-len=" << this->settings.cycle_finder_settings.cycle_max_length
              << "  min-len=" << this->settings.cycle_finder_settings.cycle_min_length
              << "  threads=" << this->settings.threads << std::endl;

    // Allocate visited bitsets for the reachability check in ChunkStartNodes.
    int max_threads = static_cast<int>(this->settings.threads);
    size_t words = (this->settings.sdbg->size() + 63) / 64;
    per_thread_visited.resize(max_threads);
    per_thread_dirty.resize(max_threads);
    for (auto &v : per_thread_visited) v.assign(words, 0);
    {
        size_t mb = (words * 8 * max_threads) / (1024 * 1024);
        std::cout << "  ▸ Memory estimate: visited bitset " << max_threads << " threads x "
                  << (words * 8 / (1024 * 1024)) << " MB = " << mb << " MB ("
                  << (mb / 1024) << " GB)" << std::endl;
    }

    map<int, vector<uint64_t>, greater<int>> start_nodes_chunked;
    size_t start_nodes_amount=this->ChunkStartNodes(start_nodes_chunked);
    std::cout << "  ▸ Start nodes: " << start_nodes_amount << std::endl;
    // The per-thread bitsets are not needed any more. One shared bitset is enough below.
    vector<vector<uint64_t>>().swap(per_thread_visited);
    vector<vector<uint32_t>>().swap(per_thread_dirty);
    visited.assign(words, 0);

    for (auto nodes_iterator = start_nodes_chunked.begin(); nodes_iterator != start_nodes_chunked.end(); nodes_iterator++) {
        const size_t cycles_in_bucket = this->FindCyclesInBucket(nodes_iterator->second);
        cumulative += cycles_in_bucket;

        malloc_trim(0);
        std::cout << "  ▸ Bucket log2=" << nodes_iterator->first << ": "
                  << nodes_iterator->second.size() << " nodes, "
                  << cycles_in_bucket << " cycles (total " << cumulative << ")" << std::endl;
    }
        // Completed cycle enumeration
        std::cout << "  ▸ Total: " << cumulative << " cycles across "
              << this->results.size() << " start nodes" << std::endl;

    const std::string cycles_path = this->settings.output_folder + "/cycles.txt";
    this->writeMapToFile(this->results, cycles_path);
    this->settings.cycles = this->results;

    return cumulative;
}

void CycleFinder::writeMapToFile(
    const std::unordered_map<uint64_t, std::vector<std::vector<uint64_t>>>& cycles,
    const std::string& filename)
{
    std::ofstream out(filename);
    if (!out.is_open()) throw std::runtime_error("Cannot write cycles to: " + filename);
    const size_t k = this->settings.sdbg->k();
    std::vector<uint8_t> seq(k);
    // Hash order differs between runs and libraries, so write in node order.
    vector<uint64_t> start_nodes;
    start_nodes.reserve(cycles.size());
    for (const auto& entry : cycles) start_nodes.push_back(entry.first);
    std::sort(start_nodes.begin(), start_nodes.end());

    for (uint64_t start_node : start_nodes) {
        const auto& cycle_vec = cycles.at(start_node);
        for (const auto& cycle : cycle_vec) {
            for (size_t i = 0; i < cycle.size(); ++i) {
                seq.assign(k, 0);
                this->settings.sdbg->GetLabel(cycle[i], seq.data());
                std::string label(k, 'N');
                for (size_t j = 0; j < k; ++j) {
                    uint8_t c = seq[j];
                    label[j] = (c >= 1 && c <= 4) ? "ACGT"[c - 1] : 'N';
                }
                if (i > 0) out << ' ';
                out << label;
            }
            out << '\n';
        }
    }
    std::cout << "  ▸ Cycles saved: " << filename << std::endl;
}

CycleFinder::~CycleFinder() {}
