#include "mcaat/cas/cas_workflow.h"
#include "mcaat/cas/cas_gene_detector.h"
#include <algorithm>
#include <atomic>
#include <mutex>
#include <set>
#include <queue>
#include <iostream>
#include <fstream>
#include <sstream>
#include <cstdlib>
#include <cmath>
#include <limits>
#include <omp.h>

CasWorkflow::CasWorkflow(SDBG& sdbg, const std::string& profiles_dir, const std::string& rules_csv_path)
    : sdbg_(sdbg), profiles_dir_(profiles_dir) {
    std::cout << __func__ << "\n";

    // Ensure OpenMP uses full CPU by default unless user explicitly configured thread count.
    if (std::getenv("OMP_NUM_THREADS") == nullptr) {
        omp_set_dynamic(0);
        omp_set_num_threads(omp_get_num_procs());
    }

    profiles_ = HMMProfiles::LoadProfilesFromDirectory(profiles_dir);
    
    // Initialize lazy-loading storage
    loaded_profiles_.resize(profiles_.size());
    profile_loaded_.resize(profiles_.size(), false);
    
    // Load rules from CSV and build indices
    // Build family index FIRST so it's available for first-gene lookup
    BuildFamilyIndex();
    LoadRulesFromCSV(rules_csv_path);
    BuildFirstGeneIndex();
}

void CasWorkflow::ApplySensitivityMode(bool enabled) {
    sensitivity_mode_ = enabled;

    if (!enabled) {
        tuning_ = WorkflowTuning{};
        return;
    }

    const bool preserve_exploratory = params_.allow_exploratory;

    params_.FIRST_GENE_MIN_DIST = 0;
    params_.FIRST_GENE_MAX_DIST = 2500;
    params_.MAX_START_CANDIDATES = 60000;
    params_.BEAM_WIDTH = 100;
    params_.MIN_NORMALIZED_SCORE = 0.2;
    params_.allow_exploratory = false;

    tuning_.first_gene_search_max_bp = 10000;
    tuning_.bfs_max_candidates = 40000;
    tuning_.max_cassette_bp = 60000;
    tuning_.intergenic_min_bp = -99;
    tuning_.intergenic_max_bp = 500;
    tuning_.max_genes = 20;
    tuning_.first_gene_bins = 100;
    tuning_.profile_window_count = 100;
    tuning_.shallow_threshold = 0.05;
    tuning_.phase1_high_confidence = 0.95;
    tuning_.phase2_high_confidence = 0.99;
}
// Legacy method - detects only downstream for backwards compatibility
std::vector<DetectedCasGene> CasWorkflow::DetectCasGenes(uint64_t repeat_node) {
    std::vector<DetectedCasGene> genes;

    auto candidates = FindStartCodonCandidates(
        repeat_node, params_.FIRST_GENE_MIN_DIST, params_.FIRST_GENE_MAX_DIST,
        params_.MAX_START_CANDIDATES, SearchDirection::DOWNSTREAM);

    if (candidates.empty()) return genes;

    std::vector<DetectedCasGene> results(candidates.size());

    #pragma omp parallel for schedule(dynamic)
    for (size_t i = 0; i < candidates.size(); ++i) {
        const auto& c = candidates[i];
        results[i] = ScoreStartNodeWithAllProfiles(c.node, c.distance, c.offset, 
                                                   SearchDirection::DOWNSTREAM);
    }

    // Deduplicate: keep best per family
    std::map<std::string, DetectedCasGene> best_per_family;
    for (const auto& r : results) {
        if (r.normalized_score >= (r.is_complete ? params_.MIN_NORMALIZED_SCORE : PartialScoreThreshold(r.profile_index))) {
            auto it = best_per_family.find(r.gene_family);
            if (it == best_per_family.end() || r.normalized_score > it->second.normalized_score) {
                best_per_family[r.gene_family] = r;
            }
        }
    }

    // Return best overall
    DetectedCasGene best;
    for (const auto& [family, gene] : best_per_family) {
        if (gene.normalized_score > best.normalized_score) {
            best = gene;
        }
    }

    if (best.is_complete) {
        genes.push_back(best);
    }
    return genes;
}

// Detect cassettes on BOTH sides of the repeat
std::vector<CasCassette> CasWorkflow::DetectAllCassettes(uint64_t repeat_node) {
    std::cout << __func__ << "\n";
    std::vector<CasCassette> cassettes;

    // Run directions sequentially so each DetectCassette call can use full OpenMP parallelism
    // internally (nested parallel regions are typically disabled and otherwise serialize hot loops).
    CasCassette upstream = DetectCassette(repeat_node, SearchDirection::UPSTREAM);
    CasCassette downstream = DetectCassette(repeat_node, SearchDirection::DOWNSTREAM);

    if (!upstream.genes.empty()) {
        cassettes.push_back(upstream);
    }
    if (!downstream.genes.empty()) {
        cassettes.push_back(downstream);
    }
    
    return cassettes;
}

// Detect cassettes for all repeat nodes from cycles_map
// After post-processing: uses repeat path first/last nodes as BFS origins,
// and marks spacer nodes as blocked so BFS does not traverse into spacer regions.
std::unordered_map<uint64_t, std::vector<CasCassette>> CasWorkflow::DetectAllCassettes(
        const std::unordered_map<uint64_t, std::vector<std::vector<uint64_t>>>& cycles_map) {
    std::cout << __func__ << " (cycles_map overload, " << cycles_map.size() << " repeat nodes)\n";

    // Build global bitvector of all cycle nodes (repeat + spacer) so traversals skip them
    cycle_nodes_.assign(sdbg_.size(), false);
    for (const auto& [start_node, cycle_list] : cycles_map) {
        for (const auto& cycle : cycle_list) {
            for (uint64_t node_id : cycle) {
                cycle_nodes_[node_id] = true;
            }
        }
    }

    std::unordered_map<uint64_t, std::vector<CasCassette>> results;

    // Repeat frequency threshold (same as CRISPRPostProcessor)
    constexpr double REPEAT_THRESHOLD = 0.85;

    for (const auto& [repeat_node, cycle_list] : cycles_map) {
        if (cycle_list.size() < 2) {
            // Need at least 2 cycles to compute frequencies
            auto cassettes = DetectAllCassettes(repeat_node);
            if (!cassettes.empty()) results[repeat_node] = std::move(cassettes);
            continue;
        }

        // ─── Step 1: Node frequency f(v) = |{cycles containing v}| / |cycles| ───
        std::unordered_map<uint64_t, int> nodeCount;
        for (const auto& cycle : cycle_list) {
            std::unordered_set<uint64_t> unique(cycle.begin(), cycle.end());
            for (uint64_t v : unique) {
                nodeCount[v]++;
            }
        }

        // ─── Step 2: Repeat set R = { v | f(v) >= tau } ───
        const int threshold = static_cast<int>(
            std::ceil(REPEAT_THRESHOLD * static_cast<double>(cycle_list.size())));
        std::unordered_set<uint64_t> repeatSet;
        for (const auto& [node, count] : nodeCount) {
            if (count >= threshold) {
                repeatSet.insert(node);
            }
        }

        if (repeatSet.empty()) {
            auto cassettes = DetectAllCassettes(repeat_node);
            if (!cassettes.empty()) results[repeat_node] = std::move(cassettes);
            continue;
        }

        // ─── Step 3: Find r0 = node in R with no repeat-internal predecessor ───
        std::unordered_set<uint64_t> successorsOfR;
        for (uint64_t u : repeatSet) {
            uint64_t outgoings[4];
            int numOut = sdbg_.OutgoingEdges(u, outgoings);
            for (int i = 0; i < numOut; ++i) {
                if (repeatSet.count(outgoings[i])) {
                    successorsOfR.insert(outgoings[i]);
                }
            }
        }

        uint64_t r0 = repeat_node;  // fallback
        bool foundStart = false;
        for (uint64_t v : repeatSet) {
            if (successorsOfR.find(v) == successorsOfR.end()) {
                r0 = v;
                foundStart = true;
                break;
            }
        }
        if (!foundStart) {
            r0 = repeatSet.count(repeat_node) ? repeat_node : *repeatSet.begin();
        }

        // ─── Step 4: Build repeat path from longest cycle containing r0 ───
        size_t bestIdx = SIZE_MAX, bestLen = 0;
        for (size_t ci = 0; ci < cycle_list.size(); ++ci) {
            if (std::find(cycle_list[ci].begin(), cycle_list[ci].end(), r0) != cycle_list[ci].end()) {
                if (cycle_list[ci].size() > bestLen) {
                    bestLen = cycle_list[ci].size();
                    bestIdx = ci;
                }
            }
        }

        if (bestIdx == SIZE_MAX) {
            // r0 not found in any cycle — fallback to old single-node behavior
            auto cassettes = DetectAllCassettes(repeat_node);
            if (!cassettes.empty()) results[repeat_node] = std::move(cassettes);
            continue;
        }

        const auto& refCycle = cycle_list[bestIdx];
        size_t r0Pos = static_cast<size_t>(std::distance(refCycle.begin(),
            std::find(refCycle.begin(), refCycle.end(), r0)));

        // Rotate cycle to start at r0
        std::vector<uint64_t> rotatedRef;
        rotatedRef.reserve(refCycle.size());
        for (size_t i = 0; i < refCycle.size(); ++i)
            rotatedRef.push_back(refCycle[(r0Pos + i) % refCycle.size()]);

        // Take leading contiguous repeat-node run as repeat path
        std::vector<uint64_t> repeatPath;
        for (size_t i = 0; i < rotatedRef.size(); ++i) {
            if (repeatSet.count(rotatedRef[i]))
                repeatPath.push_back(rotatedRef[i]);
            else
                break;
        }

        if (repeatPath.empty()) {
            auto cassettes = DetectAllCassettes(repeat_node);
            if (!cassettes.empty()) results[repeat_node] = std::move(cassettes);
            continue;
        }

        // ─── FIRST node for UPSTREAM, LAST node for DOWNSTREAM ───
        uint64_t first_node = repeatPath.front();
        uint64_t last_node  = repeatPath.back();

        std::cout << "  repeat_node=" << repeat_node
                  << " repeat_path_nodes=" << repeatPath.size()
                  << " first_node=" << first_node
                  << " last_node=" << last_node << std::endl;

        // ─── Mark spacer nodes as blocked ───
        // Spacer nodes = non-repeat nodes in every cycle for this group.
        // They are already in cycle_nodes_ from the initial pass above,
        // so BFS will not traverse into spacer regions.

        // ─── Search: UPSTREAM from first repeat node, DOWNSTREAM from last ───
        std::vector<CasCassette> cassettes;

        CasCassette upstream = DetectCassette(first_node, SearchDirection::UPSTREAM);
        upstream.repeat_node = repeat_node;  // preserve original key for result mapping

        CasCassette downstream = DetectCassette(last_node, SearchDirection::DOWNSTREAM);
        downstream.repeat_node = repeat_node;

        if (!upstream.genes.empty()) {
            cassettes.push_back(upstream);
        }
        if (!downstream.genes.empty()) {
            cassettes.push_back(downstream);
        }

        if (!cassettes.empty()) {
            results[repeat_node] = std::move(cassettes);
        }
    }

    return results;
}

// Detect cassettes using POST-PROCESSED filtered arrays.
// Uses the already-computed repeat paths and spacer nodes from CRISPRPostProcessor.
// - repeat_path.front() → UPSTREAM search origin
// - repeat_path.back()  → DOWNSTREAM search origin
// - All repeat + spacer nodes are blocked in cycle_nodes_
std::vector<std::pair<std::string, std::vector<CasCassette>>> CasWorkflow::DetectAllCassettesFromFiltered(
        const std::vector<CRISPRPostProcessor::FilteredArray>& filtered_arrays) {
    std::cout << __func__ << " (" << filtered_arrays.size() << " filtered arrays)\n";

    // Build global bitvector: block ALL repeat + spacer nodes from filtered arrays
    cycle_nodes_.assign(sdbg_.size(), false);
    for (const auto& fa : filtered_arrays) {
        for (uint64_t node_id : fa.repeat_path) {
            cycle_nodes_[node_id] = true;
        }
        for (const auto& sp_path : fa.spacer_node_paths) {
            for (uint64_t node_id : sp_path) {
                cycle_nodes_[node_id] = true;
            }
        }
    }

    std::vector<std::pair<std::string, std::vector<CasCassette>>> results;

    for (const auto& fa : filtered_arrays) {
        if (fa.repeat_path.empty()) continue;

        uint64_t first_node = fa.repeat_path.front();  // UPSTREAM origin
        uint64_t last_node  = fa.repeat_path.back();   // DOWNSTREAM origin

        std::cout << "  repeat=\"" << fa.repeat_sequence.substr(0, 30)
                  << (fa.repeat_sequence.size() > 30 ? "..." : "")
                  << "\" repeat_path_nodes=" << fa.repeat_path.size()
                  << " spacer_paths=" << fa.spacer_node_paths.size()
                  << " first_node=" << first_node
                  << " last_node=" << last_node << std::endl;

        std::vector<CasCassette> cassettes;

        CasCassette upstream = DetectCassette(first_node, SearchDirection::UPSTREAM);
        upstream.repeat_node = first_node;

        CasCassette downstream = DetectCassette(last_node, SearchDirection::DOWNSTREAM);
        downstream.repeat_node = last_node;

        if (!upstream.genes.empty()) {
            cassettes.push_back(upstream);
        }
        if (!downstream.genes.empty()) {
            cassettes.push_back(downstream);
        }

        if (!cassettes.empty()) {
            results.push_back({fa.repeat_sequence, std::move(cassettes)});
        }
    }

    return results;
}
