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

const Profile* CasWorkflow::GetProfile(size_t profile_index) const {
    if (profile_index >= loaded_profiles_.size()) {
        return nullptr;
    }
    
    // Check if already loaded (fast path, no lock needed for read)
    if (profile_loaded_[profile_index]) {
        const Profile* p = &loaded_profiles_[profile_index];
        return (p->GetLength() > 0) ? p : nullptr;
    }
    
    // Lazy load with mutex protection
    #pragma omp critical(profile_load)
    {
        // Double-check inside critical section
        if (!profile_loaded_[profile_index]) {
            loaded_profiles_[profile_index].LoadFromFile(
                profiles_dir_ + "/" + profiles_[profile_index].filename);
            profile_loaded_[profile_index] = true;
        }
    }
    
    const Profile* p = &loaded_profiles_[profile_index];
    return (p->GetLength() > 0) ? p : nullptr;
}

// PROGRESSIVE DEPTH: Quick shallow scan to reject non-promising candidates
// Returns best normalized score found in the first shallow window.
// Window = max(120 bp, 60% of profile length in bp) so that proteins whose
// conserved domain sits past position ~40 aa are not prematurely pruned.
double CasWorkflow::ScoreStartNodeShallow(
    uint64_t start_node, int start_codon_offset,
    size_t profile_index, SearchDirection direction) {
    const Profile* hmm = GetProfile(profile_index);
    if (!hmm) return 0.0;

    // Scale with profile length: scan at least 60% of the model before deciding
    const int shallow_depth = std::max(120, hmm->GetLength() * 3 * 3 / 5);  // aa→bp, 60%

    CasGeneDetector detector(sdbg_, hmm);
    auto paths = detector.BeamSearchAminoAcids(
        start_node, params_.BEAM_WIDTH, shallow_depth, start_codon_offset,
        direction);
    
    double best_score = 0.0;
    for (const auto& path : paths) {
        if (path.amino_acids.empty()) continue;
        // Use partial normalized score (score / positions_matched)
        // Even incomplete paths give a signal
        if (path.normalized_score > best_score) {
            best_score = path.normalized_score;
        }
    }
    return best_score;
}

DetectedCasGene CasWorkflow::ScoreStartNodeWithProfile(
    uint64_t start_node, int distance_from_repeat, int start_codon_offset,
    size_t profile_index, SearchDirection direction,
    bool skip_distance_check) {
    DetectedCasGene result;
    result.start_node = start_node;
    result.distance_from_repeat = distance_from_repeat;
    result.profile_name = profiles_[profile_index].filename;
    result.profile_index = profile_index;
    
    // CRITICAL: Check if profile is compatible with available space (UPSTREAM filtering)
    // Skip when caller has already validated (skip_distance_check=true)
    if (!skip_distance_check && !IsProfileCompatibleWithDistance(profiles_[profile_index], distance_from_repeat, direction)) {
        return result;  // Profile too long for available space
    }

    // OPTIMIZATION: thread-local score cache. Eliminates redundant HMM
    // computations across overlapping search windows + family refinement
    // re-scoring the same (start_node, profile_index, offset).
    // Thread-local avoids OMP lock contention; redundancy across threads is
    // rare because each parallel-for splits profiles disjointly.
    // Key encodes direction in the high bit of offset to keep upstream/downstream separate.
    using CacheKey = std::tuple<uint64_t, size_t, int>;
    int dir_offset = start_codon_offset | (direction == SearchDirection::UPSTREAM ? 0x4000 : 0);
    thread_local std::unordered_map<uint64_t,
        std::unordered_map<size_t, std::unordered_map<int, DetectedCasGene>>> tls_cache;
    {
        auto it1 = tls_cache.find(start_node);
        if (it1 != tls_cache.end()) {
            auto it2 = it1->second.find(profile_index);
            if (it2 != it1->second.end()) {
                auto it3 = it2->second.find(dir_offset);
                if (it3 != it2->second.end()) {
                    // Return cached result but re-stamp distance_from_repeat
                    // (it may differ between calls — it's an output annotation, not scoring input).
                    DetectedCasGene cached = it3->second;
                    cached.distance_from_repeat = distance_from_repeat;
                    return cached;
                }
            }
        }
    }
    
    // NOTE: ORF length check removed - caller should pre-compute and filter
    // This avoids expensive BFS inside the hot parallel loop
    
    // Use pre-loaded profile (thread-safe read-only access)
    const Profile* hmm = GetProfile(profile_index);
    if (!hmm) {
        return result;  // Profile failed to load
    }
    
    CasGeneDetector detector(sdbg_, hmm);
    auto paths = detector.BeamSearchAminoAcids(
        start_node, params_.BEAM_WIDTH, profiles_[profile_index].max_bp, start_codon_offset,
        direction);
    
    for (const auto& path : paths) {
        if (path.amino_acids.empty() || !path.is_complete) continue;
        if (static_cast<int>(path.dna_sequence.size()) > profiles_[profile_index].max_bp) continue;
        if (static_cast<int>(path.dna_sequence.size()) < profiles_[profile_index].min_bp) continue;

        if (path.normalized_score > result.normalized_score) {
            result.bit_score = path.total_score;
            result.normalized_score = path.normalized_score;
            result.gene_length = static_cast<int>(path.dna_sequence.size());
            result.end_node = path.node_path.back();
            result.node_path = path.node_path;
            result.is_complete = true;
            // Efficient amino acid string building with pre-allocation
            result.amino_acids.clear();
            result.amino_acids.reserve(path.amino_acids.size());
            for (const auto& aa : path.amino_acids) result.amino_acids += aa;
        }
    }

    // Store in thread-local cache for reuse
    tls_cache[start_node][profile_index][dir_offset] = result;
    
    return result;
}

DetectedCasGene CasWorkflow::ScoreStartNodeWithAllProfiles(
    uint64_t start_node, int distance_from_repeat, int start_codon_offset,
    SearchDirection direction) {

    DetectedCasGene best;

    // Test ALL profiles - no shortcuts
    std::vector<DetectedCasGene> results(profiles_.size());
    for (size_t i = 0; i < profiles_.size(); ++i) {
        results[i] = ScoreStartNodeWithProfile(
            start_node, distance_from_repeat, start_codon_offset, i, direction);
        results[i].gene_family = ExtractGeneFamily(profiles_[i].filename);
    }

    // Deduplicate: keep best score per family
    std::map<std::string, DetectedCasGene> best_per_family;
    for (const auto& r : results) {
        if (r.is_complete) {
            auto it = best_per_family.find(r.gene_family);
            if (it == best_per_family.end() || r.normalized_score > it->second.normalized_score) {
                best_per_family[r.gene_family] = r;
            }
        }
    }

    for (const auto& [family, gene] : best_per_family) {
        if (gene.normalized_score > best.normalized_score) {
            best = gene;
        }
    }
    return best;
}

DetectedCasGene CasWorkflow::ScoreStartNodeWithExpectedFamilies(
    uint64_t start_node, int distance_from_repeat, int start_codon_offset,
    const std::set<std::string>& expected_families, SearchDirection direction) {

    DetectedCasGene best;
    
    // Only test profiles matching expected families
    std::vector<std::pair<size_t, std::string>> to_test;
    for (const auto& family : expected_families) {
        auto it = family_to_profiles_.find(family);
        if (it != family_to_profiles_.end()) {
            for (size_t idx : it->second) {
                to_test.push_back({idx, family});
            }
        }
    }
    
    if (to_test.empty()) return best;
    
    std::vector<DetectedCasGene> results(to_test.size());
    for (size_t i = 0; i < to_test.size(); ++i) {
        results[i] = ScoreStartNodeWithProfile(
            start_node, distance_from_repeat, start_codon_offset, 
            to_test[i].first, direction);
        results[i].gene_family = to_test[i].second;
    }

    // Deduplicate: keep best score per family
    std::map<std::string, DetectedCasGene> best_per_family;
    for (const auto& r : results) {
        if (r.is_complete) {
            auto it = best_per_family.find(r.gene_family);
            if (it == best_per_family.end() || r.normalized_score > it->second.normalized_score) {
                best_per_family[r.gene_family] = r;
            }
        }
    }

    for (const auto& [family, gene] : best_per_family) {
        if (gene.normalized_score > best.normalized_score) {
            best = gene;
        }
    }
    return best;
}

DetectedCasGene CasWorkflow::ScoreStartNodeExploratory(
    uint64_t start_node, int distance_from_repeat, int start_codon_offset,
    const std::set<std::string>& detected_families, SearchDirection direction) {

    DetectedCasGene best;
    
    // Test all profiles EXCEPT already-detected families
    std::vector<std::pair<size_t, std::string>> to_test;
    for (const auto& [family, indices] : family_to_profiles_) {
        if (!detected_families.count(family)) {
            for (size_t idx : indices) {
                to_test.push_back({idx, family});
            }
        }
    }
    
    if (to_test.empty()) return best;
    
    std::vector<DetectedCasGene> results(to_test.size());
    for (size_t i = 0; i < to_test.size(); ++i) {
        results[i] = ScoreStartNodeWithProfile(
            start_node, distance_from_repeat, start_codon_offset, 
            to_test[i].first, direction);
        results[i].gene_family = to_test[i].second;
        results[i].is_putative = true;  // Exploratory finds are putative
    }

    // Deduplicate: keep best score per family
    std::map<std::string, DetectedCasGene> best_per_family;
    for (const auto& r : results) {
        if (r.is_complete) {
            auto it = best_per_family.find(r.gene_family);
            if (it == best_per_family.end() || r.normalized_score > it->second.normalized_score) {
                best_per_family[r.gene_family] = r;
            }
        }
    }

    for (const auto& [family, gene] : best_per_family) {
        if (gene.normalized_score > best.normalized_score) {
            best = gene;
        }
    }
    return best;
}

// =============================================================================
// MULTI-PROFILE SCORING: Score ONE candidate against ALL specified profiles
// in a single graph traversal. 100x fewer graph traversals!
// =============================================================================
std::vector<std::pair<size_t, DetectedCasGene>> CasWorkflow::ScoreStartNodeMultiProfile(
    uint64_t start_node, int distance_from_repeat, int start_codon_offset,
    const std::vector<std::pair<size_t, std::string>>& profile_family_pairs,
    SearchDirection direction) {
    
    std::vector<std::pair<size_t, DetectedCasGene>> results;
    if (profile_family_pairs.empty()) return results;
    
    // Build profile list for BeamSearchMultiProfile
    std::vector<std::pair<const Profile*, size_t>> profiles_for_beam;
    profiles_for_beam.reserve(profile_family_pairs.size());
    
    for (const auto& [profile_idx, family] : profile_family_pairs) {
        const Profile* p = GetProfile(profile_idx);
        if (p) {
            profiles_for_beam.push_back({p, profile_idx});
        }
    }
    
    if (profiles_for_beam.empty()) return results;
    
    // Find max profile length for depth calculation
    int max_len = 0;
    for (const auto& [p, idx] : profiles_for_beam) {
        max_len = std::max(max_len, p->GetLength());
    }
    int max_depth = static_cast<int>(max_len * 1.3 * 3);  // AA to bp, with margin
    
    // Create detector and run multi-profile beam search
    CasGeneDetector detector(sdbg_, nullptr);  // No single profile
    auto multi_results = detector.BeamSearchMultiProfile(
        start_node, params_.BEAM_WIDTH, max_depth, start_codon_offset,
        profiles_for_beam, params_.MIN_NORMALIZED_SCORE * 0.5);  // Lower threshold for beam
    
    // Convert MultiProfileResult to DetectedCasGene for each profile
    for (const auto& mr : multi_results) {
        for (size_t i = 0; i < profile_family_pairs.size(); ++i) {
            size_t profile_idx = profile_family_pairs[i].first;
            const std::string& family = profile_family_pairs[i].second;
            
            if (i >= mr.profile_scores.size()) continue;
            
            auto [total_score, normalized_score, hmm_pos] = mr.profile_scores[i];
            
            if (normalized_score >= params_.MIN_NORMALIZED_SCORE) {
                DetectedCasGene gene;
                gene.profile_name = profiles_[profile_idx].filename;
                gene.profile_index = profile_idx;
                gene.gene_family = family;
                gene.start_node = start_node;
                gene.distance_from_repeat = distance_from_repeat;
                gene.gene_length = mr.amino_acids.size() * 3;
                gene.normalized_score = normalized_score;
                gene.bit_score = total_score;
                gene.amino_acids = mr.amino_acids;
                gene.node_path = mr.node_path;
                gene.is_complete = mr.is_complete;
                gene.is_putative = false;
                
                results.push_back({profile_idx, gene});
            }
        }
    }
    
    return results;
}

DetectedCasGene CasWorkflow::ScoreStartNodeWithFirstGeneProfiles(
    uint64_t start_node, int distance_from_repeat, int start_codon_offset,
    SearchDirection direction) {
    
    DetectedCasGene best;
    
    // CRITICAL: If no first-gene profiles, detection fails silently
    if (first_gene_profile_indices_.empty()) {
        return best;  // Empty result - no profiles to test!
    }
    
    // Test all first-gene profiles (they're already filtered to ~22 profiles)
    for (size_t profile_idx : first_gene_profile_indices_) {
        auto result = ScoreStartNodeWithProfile(
            start_node, distance_from_repeat, start_codon_offset, profile_idx, direction);
        
        if (result.is_complete) {
            result.gene_family = ExtractGeneFamily(profiles_[profile_idx].filename);
            
            if (result.normalized_score > best.normalized_score) {
                best = result;
            }
        }
    }
    
    return best;
}

// SEPARATE FUNCTION FOR DOWNSTREAM - uses shallow pre-filtering to handle many candidates
DetectedCasGene CasWorkflow::ScoreStartNodeWithFirstGeneProfilesDownstream(
    uint64_t start_node, int distance_from_repeat, int start_codon_offset,
    SearchDirection direction) {
    
    DetectedCasGene best;
    
    if (first_gene_profile_indices_.empty()) {
        return best;
    }
    
    const double shallow_threshold = tuning_.shallow_threshold;
    
    // For DOWNSTREAM: pre-filter with shallow scan before full HMM
    for (size_t profile_idx : first_gene_profile_indices_) {
        // Quick shallow scan first (skip for short profiles where N-terminus may lack signal)
        if (profiles_[profile_idx].leng >= 200) {
            double shallow_score = ScoreStartNodeShallow(
                start_node, start_codon_offset, profile_idx, direction);
            if (shallow_score < shallow_threshold) {
                continue;  // Reject - no signal
            }
        }
        
        // Passed shallow filter - do full HMM scan
        auto result = ScoreStartNodeWithProfile(
            start_node, distance_from_repeat, start_codon_offset, profile_idx, direction);
        
        if (result.is_complete) {
            result.gene_family = ExtractGeneFamily(profiles_[profile_idx].filename);
            
            if (result.normalized_score > best.normalized_score) {
                best = result;
            }
        }
    }
    
    return best;
}
