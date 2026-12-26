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

// Build a profile-specific candidate window by distance binning.
// Picks at most one START candidate per bin across the allowed range,
// up to max_per_profile total candidates.
static std::vector<const StartCodonCandidate*> BuildBinnedCandidateWindow(
    const std::vector<StartCodonCandidate>& sorted_candidates,
    int allowed_min_dist, int allowed_max_dist,
    int max_per_profile) {

    std::vector<const StartCodonCandidate*> selected;
    if (sorted_candidates.empty() || max_per_profile <= 0 || allowed_min_dist > allowed_max_dist) {
        return selected;
    }

    selected.reserve(max_per_profile);

    auto lower = std::lower_bound(sorted_candidates.begin(), sorted_candidates.end(), allowed_min_dist,
        [](const StartCodonCandidate& c, int d) { return c.distance < d; });
    auto upper = std::upper_bound(sorted_candidates.begin(), sorted_candidates.end(), allowed_max_dist,
        [](int d, const StartCodonCandidate& c) { return d < c.distance; });

    if (lower == upper) {
        return selected;
    }

    const int span = std::max(1, allowed_max_dist - allowed_min_dist + 1);
    const int bin_width = std::max(1, (span + max_per_profile - 1) / max_per_profile);
    std::vector<bool> bin_taken(max_per_profile, false);

    for (auto it = lower; it != upper; ++it) {
        int bin = (it->distance - allowed_min_dist) / bin_width;
        if (bin < 0) continue;
        if (bin >= max_per_profile) bin = max_per_profile - 1;

        if (!bin_taken[bin]) {
            selected.push_back(&(*it));
            bin_taken[bin] = true;
            if (static_cast<int>(selected.size()) >= max_per_profile) {
                break;
            }
        }
    }

    return selected;
}

CasCassette CasWorkflow::DetectCassette(uint64_t repeat_node, SearchDirection direction) {
    std::cout << __func__ << "\n";
    CasCassette cassette;
    cassette.repeat_node = repeat_node;
    cassette.direction = direction;
    cassette.stop_reason_code.clear();

    const int max_cassette_bp = tuning_.max_cassette_bp;
    const int intergenic_min = tuning_.intergenic_min_bp;   // Allow overlapping genes
    const int intergenic_max = tuning_.intergenic_max_bp;   // Max intergenic gap
    const int max_genes = tuning_.max_genes;
    const int profile_window_count = tuning_.profile_window_count;

    std::set<std::string> detected_families;  // For deduplication
    
    DetectedCasGene gene1;
    size_t original_profile_index = SIZE_MAX;
    // FIRST_GENE_TOP_K is declared below where the stratified selection happens.

    // STEP 1: First gene search (profile-parallel)
    // IMPORTANT: avoid a single huge serial BFS over [min..5000], which bottlenecks on one core.
    // Each profile searches only its own expected distance window in parallel.
    int global_search_min = params_.FIRST_GENE_MIN_DIST;
    int global_search_max = tuning_.first_gene_search_max_bp;

    std::cout << " (" << first_gene_representatives_.size() << " first-gene reps, "
              << first_gene_profile_indices_.size() << " profiles)..." << std::flush;

    // =========================================================================
    // OPTIMIZATION: Single BFS to find ALL candidates, then filter per profile
    // =========================================================================
    auto all_first_gene_candidates = FindStartCodonCandidates(
        repeat_node, global_search_min, global_search_max, tuning_.bfs_max_candidates, direction);
    
    // Sort by distance for efficient filtering
    std::sort(all_first_gene_candidates.begin(), all_first_gene_candidates.end(),
        [](const StartCodonCandidate& a, const StartCodonCandidate& b) {
            return a.distance < b.distance;
        });

    // OPTIMIZATION: Scan ONLY one representative per family in Phase 1.
    // The winning family is refined to its best variant in the loop below.
    std::vector<DetectedCasGene> best_by_profile(first_gene_representatives_.size());

    #pragma omp parallel for schedule(dynamic)
    for (size_t pi = 0; pi < first_gene_representatives_.size(); ++pi) {
        size_t profile_idx = first_gene_representatives_[pi].first;
        const auto& profile = profiles_[profile_idx];

        // FIRST GENE: Distance from repeat is INDEPENDENT of gene length!
        // Don't filter by profile length - the gene can be anywhere in the search range.
        // Just use the global range and let HMM scoring decide.
        int allowed_min = global_search_min;
        int allowed_max = global_search_max;

        // Use more bins for first-gene since we're searching a wide range (0-5000bp)
        // 20 bins = ~250bp per bin, giving reasonable coverage
        const int first_gene_bins = tuning_.first_gene_bins;

        // Filter from pre-computed candidates (no BFS here!)
        auto profile_candidates = BuildBinnedCandidateWindow(
            all_first_gene_candidates, allowed_min, allowed_max, first_gene_bins);

        DetectedCasGene local_best;
        for (const auto* cptr : profile_candidates) {
            const auto& c = *cptr;

            auto result = ScoreStartNodeWithProfile(
                c.node, c.distance, c.offset, profile_idx, direction, true);

            if (result.normalized_score >= (result.is_complete ? params_.MIN_NORMALIZED_SCORE : PartialScoreThreshold(result.profile_index))) {
                result.gene_family = ExtractGeneFamily(profile.filename);
                if (result.normalized_score > local_best.normalized_score) {
                    local_best = result;
                }
            }
        }
        best_by_profile[pi] = local_best;
    }

    std::vector<DetectedCasGene> first_gene_hypotheses;
    first_gene_hypotheses.reserve(best_by_profile.size());
    for (const auto& hit : best_by_profile) {
        if (hit.normalized_score >= (hit.is_complete ? params_.MIN_NORMALIZED_SCORE : PartialScoreThreshold(hit.profile_index))) {
            first_gene_hypotheses.push_back(hit);
        }
    }

    std::sort(first_gene_hypotheses.begin(), first_gene_hypotheses.end(),
        [](const DetectedCasGene& a, const DetectedCasGene& b) {
            return a.normalized_score > b.normalized_score;
        });

    // Stratified TOP-K: keep up to PER_FAMILY hits per gene family, plus an
    // overall cap. The old flat top-10 was dominated by adaptation genes
    // (cas1/2/3) and crowded out signature genes (cas8e, cas9, cas12k, cas8c, ...)
    // which is the main reason I-E and Class-2 systems were severely under-detected.
    constexpr size_t FIRST_GENE_TOP_K = 20;
    constexpr size_t PER_FAMILY = 3;
    {
        std::vector<DetectedCasGene> kept;
        kept.reserve(std::min(FIRST_GENE_TOP_K, first_gene_hypotheses.size()));
        std::map<std::string, size_t> family_count;
        for (const auto& h : first_gene_hypotheses) {
            if (kept.size() >= FIRST_GENE_TOP_K) break;
            if (family_count[h.gene_family] >= PER_FAMILY) continue;
            family_count[h.gene_family]++;
            kept.push_back(h);
        }
        first_gene_hypotheses = std::move(kept);
    }

    std::cout << "  DEBUG: first-gene hypotheses after scoring="
              << first_gene_hypotheses.size() << std::endl;

    // Resolve TOP-K hypotheses after family refinement; keep source profile index.
    for (auto hypothesis : first_gene_hypotheses) {
        size_t hypothesis_source_profile_index = hypothesis.profile_index;

        auto family_it = family_to_profiles_.find(hypothesis.gene_family);
        if (family_it != family_to_profiles_.end() && family_it->second.size() > 1) {
            int start_offset = GetStartCodonOffset(hypothesis.start_node);
            if (start_offset < 0) start_offset = 0;

            // OPTIMIZATION: LENG-compatibility prefilter. Skip family variants
            // whose [min_bp, max_bp] range is incompatible with the observed
            // gene length (>30% off on either end). This is biggest for big
            // families: cas8b (13 variants), cas8a (9 variants).
            const int observed_bp = hypothesis.gene_length;
            std::vector<size_t> compat_variants;
            compat_variants.reserve(family_it->second.size());
            for (size_t profile_idx : family_it->second) {
                const auto& prof = profiles_[profile_idx];
                int lo = static_cast<int>(prof.min_bp * 0.7);
                int hi = static_cast<int>(prof.max_bp * 1.3);
                if (observed_bp >= lo && observed_bp <= hi) {
                    compat_variants.push_back(profile_idx);
                }
            }
            // Always keep the source profile (already a complete hit)
            if (std::find(compat_variants.begin(), compat_variants.end(),
                          hypothesis_source_profile_index) == compat_variants.end()) {
                compat_variants.push_back(hypothesis_source_profile_index);
            }

            std::vector<DetectedCasGene> family_results(compat_variants.size());

            #pragma omp parallel for schedule(dynamic)
            for (size_t f = 0; f < compat_variants.size(); ++f) {
                size_t profile_idx = compat_variants[f];
                auto fresult = ScoreStartNodeWithProfile(
                    hypothesis.start_node, hypothesis.distance_from_repeat, start_offset,
                    profile_idx, direction, true);
                if (fresult.is_complete || fresult.normalized_score >= PartialScoreThreshold(fresult.profile_index)) {
                    fresult.gene_family = hypothesis.gene_family;
                    family_results[f] = fresult;
                }
            }

            for (const auto& fresult : family_results) {
                if ((fresult.is_complete || fresult.normalized_score >= PartialScoreThreshold(fresult.profile_index)) && fresult.normalized_score > hypothesis.normalized_score) {
                    hypothesis = fresult;
                }
            }
        }

        if (!gene1.is_complete || hypothesis.normalized_score > gene1.normalized_score) {
            gene1 = hypothesis;
            original_profile_index = hypothesis_source_profile_index;
        }
    }

    if (gene1.normalized_score < (gene1.is_complete ? params_.MIN_NORMALIZED_SCORE : PartialScoreThreshold(gene1.profile_index))) {
        cassette.stop_reason_code = "NO_NEXT_GENE";
        return cassette;
    }

    // Post-output length validation: verify amino acid length vs profile bounds.
    // Soft policy: only hard-reject when extremely out of bounds; otherwise demote
    // the score and continue (banded Viterbi often truncates long multi-domain proteins).
    if (gene1.profile_index < profiles_.size()) {
        int aa_len = static_cast<int>(gene1.amino_acids.size());
        double pen = AALengthPenalty(gene1.profile_index, aa_len);
        if (pen == 0.0) {
            const auto& prof = profiles_[gene1.profile_index];
            std::cout << "  WARNING: Gene1 " << gene1.gene_family
                      << " AA length " << aa_len << " wildly outside profile bounds ["
                      << prof.min_aa << "," << prof.max_aa << "] - rejected" << std::endl;
            cassette.stop_reason_code = "NO_NEXT_GENE";
            return cassette;
        }
        if (pen < 1.0) {
            gene1.normalized_score *= pen;
        }
    }

    // =========================================================================
    // Get ALL candidate type indices that have this first gene
    // Use original_profile_index since family refinement may have changed it
    // =========================================================================
    std::vector<size_t> candidate_type_indices;
    
    auto type_it = first_gene_to_types_.find(original_profile_index);
    std::cout << "  DEBUG: original_profile_index=" << original_profile_index 
              << " profile=" << profiles_[original_profile_index].filename << std::endl;
    if (type_it != first_gene_to_types_.end()) {
        std::cout << "  DEBUG: Found " << type_it->second.size() << " types for this profile: ";
        for (const std::string& type_name : type_it->second) {
            std::cout << type_name << " ";
            for (size_t i = 0; i < type_rules_.size(); ++i) {
                if (type_rules_[i].type_class == type_name) {
                    candidate_type_indices.push_back(i);
                    break;
                }
            }
        }
        std::cout << std::endl;
    } else {
        std::cout << "  DEBUG: NO types found in first_gene_to_types_ for profile index " 
                  << original_profile_index << std::endl;
    }

    cassette.genes.push_back(gene1);
    cassette.total_distance_bp = gene1.distance_from_repeat + gene1.gene_length;
    detected_families.insert(gene1.gene_family);
    

    // =========================================================================
    // SUBSEQUENT GENES: Position-aware search
    // For UPSTREAM: only check genes BEFORE current position in rule
    // For DOWNSTREAM: only check genes AFTER current position in rule
    // =========================================================================
    for (int iter = 0; iter < max_genes && cassette.total_distance_bp < max_cassette_bp; ++iter) {
        const DetectedCasGene& prev_gene = cassette.genes.back();
        
        // =====================================================================
        // PROFILE-LENGTH-TARGETED SEARCH (PLTS) - Profile-Major
        // =====================================================================
        // For each profile:
        //   1. Calculate WHERE its START codon should be: D = profile_length + gap
        //   2. Find STARTs only in [D - gap_max, D + gap_tolerance] (~300bp window)
        //   3. Shallow scan - if promising, do full scan
        //   4. If score > threshold, extend ±25% to find optimal
        //
        // UPSTREAM: D = next_gene_length + gap, gap ∈ [-24, 300]
        //   So for profile of length L: search [L - 24, L + 300]
        //
        // DOWNSTREAM: D = prev_gene_length + gap
        //   Search window is just [prev_len - 24, prev_len + 300]
        // =====================================================================
        
        uint64_t search_origin = prev_gene.start_node;
        int prev_gene_len = prev_gene.gene_length;
        
        
        DetectedCasGene next_gene;
        
        // ---------------------------------------------------------------------
        // Collect expected families from candidate types
        // ---------------------------------------------------------------------
        std::set<std::string> expected_families;
        if (!candidate_type_indices.empty()) {
            for (size_t type_idx : candidate_type_indices) {
                const auto& rule = type_rules_[type_idx];
                for (const auto& alt_set : rule.mandatory_families) {
                    for (const auto& fam : alt_set) {
                        if (detected_families.count(fam) == 0) {
                            expected_families.insert(fam);
                        }
                    }
                }
                for (const auto& alt_set : rule.accessory_families) {
                    for (const auto& fam : alt_set) {
                        if (detected_families.count(fam) == 0) {
                            expected_families.insert(fam);
                        }
                    }
                }
            }
        }
        
        
        // If no expected families from type rules, skip to Phase 2 exploratory
        bool skip_phase1 = expected_families.empty();
        
        std::cout << "  DEBUG iter " << iter << ": prev_gene=" << prev_gene.gene_family 
                  << " dist=" << prev_gene.distance_from_repeat << " len=" << prev_gene.gene_length
                  << " | candidate_types=" << candidate_type_indices.size()
                  << " expected_families=" << expected_families.size()
                  << " skip_phase1=" << skip_phase1 << std::endl;
        
        // ---------------------------------------------------------------------
        // PROFILE-MAJOR SEARCH (profile-parallel candidate discovery)
        // ---------------------------------------------------------------------
        std::vector<std::pair<size_t, std::string>> representative_profiles;
        
        for (const auto& fam : expected_families) {
            auto it = family_to_profiles_.find(fam);
            if (it != family_to_profiles_.end() && !it->second.empty()) {
                // OPTIMIZATION: One representative (longest LENG) per family.
                // Phase 1 only needs to know IF a family hits at a candidate site;
                // the family-refinement pass at the winning site (further below)
                // picks the best variant. This avoids re-scoring all 13 cas8b
                // variants at every BFS candidate.
                size_t best_idx = it->second[0];
                for (size_t idx : it->second) {
                    if (profiles_[idx].leng > profiles_[best_idx].leng) best_idx = idx;
                }
                representative_profiles.push_back({best_idx, fam});
            }
        }

        // =========================================================================
        // PHASE 1: Type-guided search (skip if no expected families)
        // GEOMETRY:
        //   UPSTREAM: dist(prev_start -> next_start) = next_gene_len + gap
        //   DOWNSTREAM: dist(prev_start -> next_start) = prev_gene_len + gap
        // =========================================================================
        
        // Declare outside of conditional block so they're accessible later
        DetectedCasGene best_gene;
        
        if (!skip_phase1 && !representative_profiles.empty()) {
            int phase1_search_min, phase1_search_max;
            
            if (direction == SearchDirection::DOWNSTREAM) {
                // DOWNSTREAM: search range is constant (depends only on prev_gene_len)
                phase1_search_min = prev_gene_len + intergenic_min;
                phase1_search_max = prev_gene_len + intergenic_max;
            } else {
                // UPSTREAM: search range depends on profile lengths
                // dist = next_gene_len + gap
                //   next_gene_len ∈ [min_bp, max_bp] (already -15%/+25% of LENG*3)
                //   gap ∈ [INTERGENIC_MIN, INTERGENIC_MAX]
                phase1_search_min = std::numeric_limits<int>::max();
                phase1_search_max = 0;
                
                for (const auto& [profile_idx, family] : representative_profiles) {
                    const auto& profile = profiles_[profile_idx];
                    int prof_min = profile.min_bp + intergenic_min;
                    int prof_max = profile.max_bp + intergenic_max;
                    phase1_search_min = std::min(phase1_search_min, prof_min);
                    phase1_search_max = std::max(phase1_search_max, prof_max);
                }
            }
        
        // Single BFS to find ALL candidates in the widest range
        auto all_phase1_candidates = FindStartCodonCandidatesFromNode(
            search_origin, phase1_search_min, phase1_search_max, tuning_.bfs_max_candidates, direction);
        
        std::cout << "  DEBUG Phase1: profiles=" << representative_profiles.size()
                  << " search_range=[" << phase1_search_min << "," << phase1_search_max << "]"
                  << " BFS found " << all_phase1_candidates.size() << " candidates" << std::endl;
        
            // Sort by distance for efficient filtering
            std::sort(all_phase1_candidates.begin(), all_phase1_candidates.end(),
                [](const StartCodonCandidate& a, const StartCodonCandidate& b) {
                    return a.distance < b.distance;
                });

            // For each profile, filter to matching distance range and score
            std::atomic<bool> found_good_gene{false};
            std::mutex best_mutex;
            
            #pragma omp parallel for schedule(dynamic)
            for (size_t pi = 0; pi < representative_profiles.size(); ++pi) {
            if (found_good_gene.load(std::memory_order_relaxed)) continue;
            
            const auto& [profile_idx, family] = representative_profiles[pi];
            const auto& profile = profiles_[profile_idx];
            
            // Direction-aware distance range for THIS profile
            // CRITICAL GEOMETRY:
            //   UPSTREAM: dist = next_gene_len + gap
            //     - next_gene_len ∈ [min_bp, max_bp] (already -15%/+25% of LENG*3)
            //     - gap ∈ [INTERGENIC_MIN, INTERGENIC_MAX]
            //     - So dist ∈ [min_bp + INTERGENIC_MIN, max_bp + INTERGENIC_MAX]
            //   DOWNSTREAM: dist = prev_gene_len + gap → independent of profile_bp!
            int allowed_min, allowed_max;
            if (direction == SearchDirection::UPSTREAM) {
                // Use min_bp/max_bp directly (already encode -15%/+25% tolerance)
                allowed_min = profile.min_bp + intergenic_min;
                // Maximum: longest tolerated gene + maximum gap
                allowed_max = profile.max_bp + intergenic_max;
            } else {
                // DOWNSTREAM: distance is fixed regardless of which profile we're testing
                allowed_min = prev_gene_len + intergenic_min;
                allowed_max = prev_gene_len + intergenic_max;
            }

            // Filter from pre-computed candidates (no BFS here!)
            auto profile_candidates = BuildBinnedCandidateWindow(
                all_phase1_candidates, allowed_min, allowed_max, profile_window_count);
            
            // Test ALL candidates that pass shallow threshold, not just the best one
            // This avoids missing genes when a wrong START has higher shallow score
            for (const auto* cptr : profile_candidates) {
                if (found_good_gene.load(std::memory_order_relaxed)) break;
                
                bool skip_shallow = (profiles_[profile_idx].leng < 200);
                double shallow_score = skip_shallow ? tuning_.shallow_threshold :
                    ScoreStartNodeShallow(cptr->node, cptr->offset, profile_idx, direction);
                
                if (shallow_score >= tuning_.shallow_threshold) {
                    const auto& c = *cptr;
                    int global_dist = prev_gene.distance_from_repeat + c.distance;
                    
                    auto result = ScoreStartNodeWithProfile(
                        c.node, global_dist, c.offset, profile_idx, direction, true);
                    
                    if (result.normalized_score >= (result.is_complete ? params_.MIN_NORMALIZED_SCORE : PartialScoreThreshold(result.profile_index))) {
                        result.gene_family = family;
                        std::lock_guard<std::mutex> lock(best_mutex);
                        if (result.normalized_score > best_gene.normalized_score) {
                            best_gene = result;
                            // Only early exit on very high confidence hits
                            if (result.normalized_score >= tuning_.phase1_high_confidence) {
                                found_good_gene.store(true, std::memory_order_relaxed);
                            }
                        }
                    }
                }
            }
        }  // end omp parallel for
        }  // end if (!skip_phase1)
        
        std::cout << "  DEBUG Phase1 result: best_gene.is_complete=" << best_gene.is_complete
                  << " score=" << best_gene.normalized_score << std::endl;
        
        if (best_gene.is_complete || best_gene.normalized_score >= PartialScoreThreshold(best_gene.profile_index)) {
            next_gene = best_gene;
        }
        
        // FAMILY REFINEMENT if we found something
        if (next_gene.normalized_score >= (next_gene.is_complete ? params_.MIN_NORMALIZED_SCORE : PartialScoreThreshold(next_gene.profile_index))) {
            
            auto family_it = family_to_profiles_.find(next_gene.gene_family);
            if (family_it != family_to_profiles_.end() && family_it->second.size() > 1) {
                
                // Get the actual start codon offset within the node
                int start_offset = GetStartCodonOffset(next_gene.start_node);
                if (start_offset < 0) start_offset = 0;  // Fallback

                // OPTIMIZATION: LENG-compatibility prefilter (same as gene1 refinement).
                const int observed_bp = next_gene.gene_length;
                const size_t source_pidx = next_gene.profile_index;
                std::vector<size_t> compat_variants;
                compat_variants.reserve(family_it->second.size());
                for (size_t pidx : family_it->second) {
                    const auto& prof = profiles_[pidx];
                    int lo = static_cast<int>(prof.min_bp * 0.7);
                    int hi = static_cast<int>(prof.max_bp * 1.3);
                    if (observed_bp >= lo && observed_bp <= hi) {
                        compat_variants.push_back(pidx);
                    }
                }
                if (source_pidx != SIZE_MAX &&
                    std::find(compat_variants.begin(), compat_variants.end(), source_pidx) == compat_variants.end()) {
                    compat_variants.push_back(source_pidx);
                }

                // Use the already-found start node directly (no re-search needed)
                std::vector<DetectedCasGene> family_results(compat_variants.size());
                
                #pragma omp parallel for schedule(dynamic)
                for (size_t f = 0; f < compat_variants.size(); ++f) {
                    size_t pidx = compat_variants[f];
                    // Score at the SAME start node with correct offset
                    auto result = ScoreStartNodeWithProfile(
                        next_gene.start_node, next_gene.distance_from_repeat, 
                        start_offset,
                        pidx, direction, true);
                    if (result.is_complete || result.normalized_score >= PartialScoreThreshold(result.profile_index)) {
                        result.gene_family = next_gene.gene_family;
                        family_results[f] = result;
                    }
                }
                
                for (const auto& result : family_results) {
                    if ((result.is_complete || result.normalized_score >= PartialScoreThreshold(result.profile_index)) && result.normalized_score > next_gene.normalized_score) {
                        next_gene = result;
                    }
                }
            }
        }

        // ---------------------------------------------------------------------
        // PHASE 2: Exploratory search (if Phase 1 fails OR was skipped)
        // Uses profile-major approach - tests ALL remaining families
        // ---------------------------------------------------------------------
        if (skip_phase1 || (params_.allow_exploratory &&
            (next_gene.normalized_score < (next_gene.is_complete ? params_.MIN_NORMALIZED_SCORE : PartialScoreThreshold(next_gene.profile_index))))) {
            
            std::cout << "  DEBUG: Entering Phase 2 (skip_phase1=" << skip_phase1 
                      << " allow_exploratory=" << params_.allow_exploratory << ")" << std::endl;
            
            // Collect profiles not yet detected
            std::vector<std::pair<size_t, std::string>> profiles_to_explore;
            for (const auto& [family, indices] : family_to_profiles_) {
                if (detected_families.count(family)) continue;  // Already detected
                for (size_t idx : indices) {
                    profiles_to_explore.push_back({idx, family});
                }
            }
            
            // =========================================================================
            // OPTIMIZATION: Compute global search range and find candidates ONCE
            // =========================================================================
            int global_search_min, global_search_max;
            
            if (direction == SearchDirection::DOWNSTREAM) {
                // DOWNSTREAM: search range is constant (depends only on prev_gene_len)
                global_search_min = prev_gene_len + intergenic_min;
                global_search_max = prev_gene_len + intergenic_max;
            } else {
                // UPSTREAM: search range depends on profile lengths
                // dist = next_gene_len + gap
                //   next_gene_len ∈ [min_bp, max_bp] (already -15%/+25% of LENG*3)
                //   gap ∈ [INTERGENIC_MIN, INTERGENIC_MAX]
                global_search_min = std::numeric_limits<int>::max();
                global_search_max = 0;
                
                for (const auto& [profile_idx, family] : profiles_to_explore) {
                    const auto& profile = profiles_[profile_idx];
                    int search_min = profile.min_bp + intergenic_min;
                    int search_max = profile.max_bp + intergenic_max;
                    global_search_min = std::min(global_search_min, search_min);
                    global_search_max = std::max(global_search_max, search_max);
                }
            }
            
            // Single BFS to find ALL candidates in the widest range
            auto all_candidates = FindStartCodonCandidatesFromNode(
                search_origin, global_search_min, global_search_max, 
                tuning_.bfs_max_candidates, direction);
            
            std::cout << "  DEBUG Phase2: profiles=" << profiles_to_explore.size()
                      << " search_range=[" << global_search_min << "," << global_search_max << "]"
                      << " BFS found " << all_candidates.size() << " candidates" << std::endl;
            
            // Sort by distance for BuildBinnedCandidateWindow's binary search
            std::sort(all_candidates.begin(), all_candidates.end(),
                [](const StartCodonCandidate& a, const StartCodonCandidate& b) {
                    return a.distance < b.distance;
                });
            
            // Profile-major search: for each profile, filter candidates by distance
            DetectedCasGene best_p2;
            std::atomic<bool> found_high_confidence_p2{false};
            std::mutex p2_mutex;
            
            #pragma omp parallel for schedule(dynamic)
            for (int p = 0; p < static_cast<int>(profiles_to_explore.size()); ++p) {
                if (found_high_confidence_p2.load(std::memory_order_relaxed)) continue;
                const auto& [profile_idx, family] = profiles_to_explore[p];
                const auto& profile = profiles_[profile_idx];
                
                // Calculate allowed distance range for this profile
                // CRITICAL GEOMETRY:
                //   UPSTREAM: dist = next_gene_len + gap
                //     - next_gene_len ∈ [min_bp, max_bp] (already -15%/+25% of LENG*3)
                //     - gap ∈ [INTERGENIC_MIN, INTERGENIC_MAX]
                //   DOWNSTREAM: dist = prev_gene_len + gap → independent of profile!
                int allowed_min, allowed_max;
                if (direction == SearchDirection::UPSTREAM) {
                    allowed_min = profile.min_bp + intergenic_min;
                    allowed_max = profile.max_bp + intergenic_max;
                } else {
                    // DOWNSTREAM: distance is fixed regardless of which profile we're testing
                    allowed_min = prev_gene_len + intergenic_min;
                    allowed_max = prev_gene_len + intergenic_max;
                }
                
                // Filter from pre-computed candidates (no BFS here!)
                auto profile_candidates = BuildBinnedCandidateWindow(
                    all_candidates, allowed_min, allowed_max, profile_window_count);
                if (profile_candidates.empty()) continue;
                
                // Test this profile against candidates
                DetectedCasGene local_best_p2;
                for (const auto* cptr : profile_candidates) {
                    if (found_high_confidence_p2.load(std::memory_order_relaxed)) break;

                    const auto& c = *cptr;

                    // Skip ORF length check - HMM will filter garbage
                    int global_dist = prev_gene.distance_from_repeat + c.distance;
                    
                    auto result = ScoreStartNodeWithProfile(
                        c.node, global_dist, c.offset, profile_idx, direction, true);
                    
                    if (result.normalized_score >= (result.is_complete ? params_.MIN_NORMALIZED_SCORE : 0.5)) {
                        result.gene_family = family;
                        result.is_putative = true;
                        if (result.normalized_score > local_best_p2.normalized_score) {
                            local_best_p2 = result;
                        }
                        if (result.normalized_score >= tuning_.phase2_high_confidence) {
                            found_high_confidence_p2.store(true, std::memory_order_relaxed);
                            break;
                        }
                    }
                }

                if (local_best_p2.is_complete || local_best_p2.normalized_score >= PartialScoreThreshold(local_best_p2.profile_index)) {
                    std::lock_guard<std::mutex> lock(p2_mutex);
                    if (local_best_p2.normalized_score > best_p2.normalized_score) {
                        best_p2 = local_best_p2;
                    }
                }
            }
            
            if ((best_p2.is_complete || best_p2.normalized_score >= PartialScoreThreshold(best_p2.profile_index)) && best_p2.normalized_score > next_gene.normalized_score) {
                next_gene = best_p2;
            }
        }

        // ---------------------------------------------------------------------
        // Add gene if found, otherwise stop
        // ---------------------------------------------------------------------
        if (next_gene.normalized_score < (next_gene.is_complete ? params_.MIN_NORMALIZED_SCORE : PartialScoreThreshold(next_gene.profile_index))) {
            std::cout << "  DEBUG: No gene found (is_complete=" << next_gene.is_complete 
                      << " score=" << next_gene.normalized_score << ")" << std::endl;
            cassette.stop_reason_code = "NO_NEXT_GENE";
            break;
        }

        // Post-output length validation: verify amino acid length vs profile bounds.
        // Soft policy: only hard-skip when extremely out of bounds, and do NOT abort
        // the entire cassette walk - just drop this gene and try the next iteration.
        if (next_gene.profile_index < profiles_.size()) {
            int aa_len = static_cast<int>(next_gene.amino_acids.size());
            double pen = AALengthPenalty(next_gene.profile_index, aa_len);
            if (pen == 0.0) {
                const auto& prof = profiles_[next_gene.profile_index];
                std::cout << "  WARNING: Gene " << next_gene.gene_family
                          << " AA length " << aa_len << " wildly outside profile bounds ["
                          << prof.min_aa << "," << prof.max_aa << "] - skipped (cassette continues)" << std::endl;
                cassette.stop_reason_code = "NO_NEXT_GENE";
                break;
            }
            if (pen < 1.0) {
                next_gene.normalized_score *= pen;
            }
        }

        // Verify intergenic gap is biologically plausible
        // delta = distance from prev_gene.start_node to next_gene.start_node
        // For UPSTREAM: delta = gap + next_gene.gene_length
        // For DOWNSTREAM: delta = gap (gene extends away from prev)
        int delta = next_gene.distance_from_repeat - prev_gene.distance_from_repeat;
        int actual_gap;
        if (direction == SearchDirection::UPSTREAM) {
            actual_gap = delta - next_gene.gene_length;
        } else {
            // DOWNSTREAM: prev_gene extends toward next_gene
            // delta = prev_gene.gene_length + gap
            actual_gap = delta - prev_gene.gene_length;
        }
        
        if (actual_gap < intergenic_min || actual_gap > intergenic_max) {
            std::cout << "  DEBUG: Gap out of range! delta=" << delta << " actual_gap=" << actual_gap
                      << " allowed=[" << intergenic_min << "," << intergenic_max << "]" << std::endl;
            cassette.stop_reason_code = "GAP_FAIL";
            break;
        }


        cassette.genes.push_back(next_gene);
        cassette.total_distance_bp = next_gene.distance_from_repeat + next_gene.gene_length;
        detected_families.insert(next_gene.gene_family);
        
        // Narrow candidate types based on detected gene family
        // BUT: keep at least one type to avoid losing all context
        if (!candidate_type_indices.empty() && !next_gene.gene_family.empty()) {
            auto narrowed = NarrowCandidateTypesByFamily(
                candidate_type_indices, next_gene.gene_family);
            // Only narrow if we still have candidates; otherwise keep searching broadly
            if (!narrowed.empty()) {
                candidate_type_indices = narrowed;
            }
            // If narrowed is empty, keep the old candidate_type_indices
            // This handles unexpected genes without killing the search
        }
        
        // Update detected_type if narrowed to a single candidate and the rule is satisfied.
        if (candidate_type_indices.size() == 1) {
            const auto& rule = type_rules_[candidate_type_indices[0]];
            auto [mandatory_matches, total_matches] = ScoreTypeMatch(candidate_type_indices[0], detected_families);
            if (mandatory_matches >= rule.min_mandatory && total_matches >= rule.min_genes) {
                cassette.detected_type = rule.type_class;
            }
        } else if (candidate_type_indices.empty() && cassette.detected_type.empty()) {
            cassette.detected_type = "Unknown";
        }
    }

    // Final type determination - score all candidate types and pick best.
    // Score = mandatory*1000 + subtype_tag_bonus + total*10 + 50*log(db_count+1)
    //  - mandatory_matches dominates structural recognition
    //  - subtype_tag_bonus exploits subtype tags embedded in profile filenames
    //    (e.g. "csm3gr7_III-A_III-D" boosts both III-A and III-D), which is the
    //    only signal that distinguishes III-A vs III-D and III-B vs III-C since
    //    those pairs share identical gene families
    //  - total_matches breaks ties next
    //  - 50*log(db_count+1) is a meaningful prior favouring prevalent subtypes
    if (cassette.detected_type.empty()) {
        auto subtype_bonus_for = [&](const std::string& type_class) {
            double bonus = 0.0;
            for (const auto& g : cassette.genes) {
                if (g.profile_index >= profiles_.size()) continue;
                auto tags = ExtractSubtypeTags(profiles_[g.profile_index].filename);
                if (tags.count(type_class)) {
                    bonus += 100.0 * std::max(0.0, g.normalized_score);
                }
            }
            return bonus;
        };

        auto score_candidates = [&](const std::vector<size_t>& indices) -> bool {
            double best_score = -1.0;
            size_t best_idx   = 0;
            for (size_t type_idx : indices) {
                auto [mandatory_matches, total_matches] = ScoreTypeMatch(type_idx, detected_families);
                const auto& rule = type_rules_[type_idx];
                if (mandatory_matches >= rule.min_mandatory && total_matches >= rule.min_genes) {
                    double sc = mandatory_matches * 1000.0
                              + subtype_bonus_for(rule.type_class)
                              + total_matches     *   10.0
                              + 50.0 * std::log(static_cast<double>(rule.db_count) + 1.0);
                    if (sc > best_score) {
                        best_score = sc;
                        best_idx   = type_idx;
                    }
                }
            }
            if (best_score >= 0.0) {
                cassette.detected_type = type_rules_[best_idx].type_class;
                return true;
            }
            return false;
        };

        if (!candidate_type_indices.empty()) {
            if (!score_candidates(candidate_type_indices)) {
                cassette.detected_type = "Unknown";
            }
        } else {
            auto all_candidates = FindCandidateTypes(detected_families);
            if (!score_candidates(all_candidates)) {
                cassette.detected_type = "Unknown";
            }
        }
    }

    cassette.reached_limit = (cassette.total_distance_bp >= max_cassette_bp);
    if (cassette.reached_limit || (cassette.genes.size() > 1 && cassette.stop_reason_code.empty())) {
        cassette.stop_reason_code = "LIMIT_REACHED";
    }
    
    // CRITICAL: For upstream cassettes, reverse gene order to maintain biological operon direction
    // Upstream search finds closest gene first (near repeat), but biological operon starts farthest
    // Example: gene3 <-- gene2 <-- gene1 <-- REPEAT
    //   Discovery order: gene1, gene2, gene3 (closest to farthest)
    //   Biological order: gene3, gene2, gene1 (operon start to end)
    if (direction == SearchDirection::UPSTREAM && !cassette.genes.empty()) {
        std::reverse(cassette.genes.begin(), cassette.genes.end());
    }
    
    return cassette;
}
