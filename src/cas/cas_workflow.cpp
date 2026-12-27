#include "cas/cas_workflow.h"

#include <cstddef>
#include <cstdlib>
#include <iostream>
#include <omp.h>
#include <utility>

namespace mcaat {

namespace {

/// Longest part of a repeat that the log shows.
constexpr size_t kLoggedRepeatLength = 30;

/// Uses all processors unless the user set a thread count.
void UseAllProcessorsByDefault() {
    if (std::getenv("OMP_NUM_THREADS") == nullptr) {
        omp_set_dynamic(0);
        omp_set_num_threads(omp_get_num_procs());
    }
}

std::string ShortenForLog(const std::string& sequence) {
    if (sequence.size() <= kLoggedRepeatLength) return sequence;
    return sequence.substr(0, kLoggedRepeatLength) + "...";
}

}  // namespace

CasWorkflow::CasWorkflow(const SDBG& sdbg, const std::string& profiles_dir,
                         const std::string& rules_csv_path)
    : sdbg_(sdbg),
      library_(profiles_dir),
      classifier_(library_, rules_csv_path),
      cassette_finder_({sdbg_, library_, classifier_, options_, search_options_, blocked_nodes_}) {
    UseAllProcessorsByDefault();
    library_.Preload(classifier_.FirstGeneProfiles());
}

void CasWorkflow::ApplySensitivityMode(bool enabled) {
    search_options_ = CasSearchOptions{};
    if (!enabled) return;

    options_.first_gene_min_distance = 0;
    options_.beam_width = 100;
    options_.min_normalized_score = 0.2;
    options_.allow_exploratory = false;

    search_options_.first_gene_search_max_bp = 10000;
    search_options_.bfs_max_candidates = 40000;
    search_options_.max_cassette_bp = 60000;
    search_options_.intergenic_min_bp = -99;
    search_options_.intergenic_max_bp = 500;
    search_options_.max_genes = 20;
    search_options_.first_gene_bins = 100;
    search_options_.profile_window_count = 100;
    search_options_.shallow_threshold = 0.05;
    search_options_.phase1_high_confidence = 0.95;
    search_options_.phase2_high_confidence = 0.99;
}

ArrayCassettes CasWorkflow::DetectAllCassettes(const std::vector<MappedArray>& arrays) {
    std::cout << "DetectAllCassettesFromFiltered (" << arrays.size() << " filtered arrays)\n";
    ResetBlockedNodes();
    for (const MappedArray& array : arrays) {
        BlockNodes(array.repeat_path);
        for (const NodePath& spacer : array.spacer_node_paths) {
            BlockNodes(spacer);
        }
    }

    ArrayCassettes results;
    for (const MappedArray& array : arrays) {
        if (array.repeat_path.empty()) continue;
        const uint64_t first_node = array.repeat_path.front();
        const uint64_t last_node = array.repeat_path.back();
        std::cout << "  repeat=\"" << ShortenForLog(array.repeat_sequence)
                  << "\" repeat_path_nodes=" << array.repeat_path.size()
                  << " spacer_paths=" << array.spacer_node_paths.size()
                  << " first_node=" << first_node << " last_node=" << last_node << std::endl;
        std::vector<CasCassette> cassettes = DetectAround(first_node, last_node);
        if (!cassettes.empty()) results.push_back({array.repeat_sequence, std::move(cassettes)});
    }
    return results;
}

void CasWorkflow::BlockNodes(const NodePath& nodes) {
    for (const uint64_t node : nodes) {
        blocked_nodes_[node] = true;
    }
}

/// Searches upstream of the first and downstream of the last node of a repeat. One side after
/// the other, because the search of one side already uses all threads.
std::vector<CasCassette> CasWorkflow::DetectAround(uint64_t first_node, uint64_t last_node) {
    std::vector<CasCassette> cassettes;
    for (const CasCassette& cassette :
         {cassette_finder_.DetectCassette(first_node, SearchDirection::kUpstream),
          cassette_finder_.DetectCassette(last_node, SearchDirection::kDownstream)}) {
        if (!cassette.genes.empty()) cassettes.push_back(cassette);
    }
    return cassettes;
}

}  // namespace mcaat
