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

std::string CasWorkflow::GetNodeSequence(uint64_t node_id) {
    const uint32_t k = sdbg_.k();
    std::vector<uint8_t> seq(k);
    sdbg_.GetLabel(node_id, seq.data());
    std::string result;
    result.reserve(k);
    for (uint32_t i = 0; i < k; ++i) {
        switch (seq[i]) {
            case 1: result += 'A'; break;
            case 2: result += 'C'; break;
            case 3: result += 'G'; break;
            case 4: result += 'T'; break;
            default: result += 'N'; break;
        }
    }
    return result;
}

int CasWorkflow::GetStartCodonOffset(uint64_t node_id) {
    std::string seq = GetNodeSequence(node_id);
    if (seq.length() < 3) return -1;
    for (size_t i = 0; i + 2 < seq.length(); ++i) {
        std::string codon = seq.substr(i, 3);
        if (codon == "ATG" || codon == "GTG" || codon == "TTG") {
            return static_cast<int>(i);
        }
    }
    return -1;
}

bool CasWorkflow::HasStartCodon(uint64_t node_id) {
    return GetStartCodonOffset(node_id) >= 0;
}

int CasWorkflow::GetStopCodonOffset(uint64_t node_id) {
    std::string seq = GetNodeSequence(node_id);
    if (seq.length() < 3) return -1;
    for (size_t i = 0; i + 2 < seq.length(); ++i) {
        std::string codon = seq.substr(i, 3);
        if (codon == "TAA" || codon == "TAG" || codon == "TGA") {
            return static_cast<int>(i);
        }
    }
    return -1;
}

bool CasWorkflow::HasStopCodon(uint64_t node_id) {
    return GetStopCodonOffset(node_id) >= 0;
}

// Estimate minimum ORF length from a start codon position (DOWNSTREAM direction)
// Returns length in bp until first stop codon (or max_search if no stop found)
// This is a quick filter - doesn't need to be perfect, just catch obviously short ORFs
int CasWorkflow::EstimateORFLength(uint64_t start_node, int start_offset, int max_search) {
    const uint32_t k = sdbg_.k();
    std::string current_seq = GetNodeSequence(start_node).substr(start_offset);
    int bp_count = current_seq.length();
    
    // Check initial sequence for stop codons
    for (size_t i = 0; i + 2 < current_seq.length(); i += 3) {
        std::string codon = current_seq.substr(i, 3);
        if (codon == "TAA" || codon == "TAG" || codon == "TGA") {
            return i;  // Found stop codon
        }
    }
    
    // If initial sequence is long enough, return early
    if (bp_count >= max_search) return bp_count;
    
    // Simple BFS to extend and find stop codon
    std::set<uint64_t> visited;
    std::queue<std::pair<uint64_t, std::string>> q;
    q.push({start_node, current_seq});
    visited.insert(start_node);
    
    while (!q.empty() && bp_count < max_search) {
        auto [node, seq] = q.front();
        q.pop();
        
        uint64_t out[4];
        int outdeg = sdbg_.OutgoingEdges(node, out);
        
        // Follow first valid edge (greedy approximation)
        for (int i = 0; i < outdeg; ++i) {
            if (sdbg_.IsValidEdge(out[i]) && !visited.count(out[i])
                && (cycle_nodes_.empty() || !cycle_nodes_[out[i]])) {
                visited.insert(out[i]);
                char next_base = GetNodeSequence(out[i]).back();
                std::string extended = seq + next_base;
                bp_count++;
                
                // Check if we completed a codon
                if (extended.length() >= 3 && extended.length() % 3 == 0) {
                    std::string last_codon = extended.substr(extended.length() - 3, 3);
                    if (last_codon == "TAA" || last_codon == "TAG" || last_codon == "TGA") {
                        return bp_count;  // Found stop codon
                    }
                }
                
                if (bp_count >= max_search) return bp_count;
                
                q.push({out[i], extended.length() > 100 ? extended.substr(extended.length() - 100) : extended});
                break;  // Only follow one path (greedy)
            }
        }
    }
    
    return bp_count;  // No stop found within search range
}

// Estimate minimum ORF length from a START codon position (UPSTREAM direction)
// Searches BACKWARDS using IncomingEdges to find STOP codon
// Returns length in bp until first stop codon (or max_search if no stop found)
int CasWorkflow::EstimateORFLengthReverse(uint64_t start_node, int start_offset, int max_search) {
    const uint32_t k = sdbg_.k();
    std::string node_seq = GetNodeSequence(start_node);
    
    // Start with sequence before start codon (reverse direction)
    std::string current_seq;
    if (start_offset > 0) {
        current_seq = node_seq.substr(0, start_offset);
        // Reverse it since we're going backwards
        std::reverse(current_seq.begin(), current_seq.end());
    }
    
    int bp_count = current_seq.length();
    
    // Check initial sequence for stop codons (reading backwards)
    for (size_t i = 0; i + 2 < current_seq.length(); i += 3) {
        std::string codon = current_seq.substr(i, 3);
        // Reverse the codon to check (we're reading backwards)
        std::reverse(codon.begin(), codon.end());
        if (codon == "TAA" || codon == "TAG" || codon == "TGA") {
            return i;  // Found stop codon
        }
    }
    
    if (bp_count >= max_search) return bp_count;
    
    // BFS backwards using IncomingEdges
    std::set<uint64_t> visited;
    std::queue<std::pair<uint64_t, std::string>> q;
    q.push({start_node, current_seq});
    visited.insert(start_node);
    
    while (!q.empty() && bp_count < max_search) {
        auto [node, seq] = q.front();
        q.pop();
        
        uint64_t in[4];
        int indeg = sdbg_.IncomingEdges(node, in);
        
        // Follow first valid edge (greedy approximation)
        for (int i = 0; i < indeg; ++i) {
            if (sdbg_.IsValidEdge(in[i]) && !visited.count(in[i])
                && (cycle_nodes_.empty() || !cycle_nodes_[in[i]])) {
                visited.insert(in[i]);
                char prev_base = GetNodeSequence(in[i])[0];  // First nucleotide of incoming node
                std::string extended = seq + prev_base;
                bp_count++;
                
                // Check if we completed a codon
                if (extended.length() >= 3 && extended.length() % 3 == 0) {
                    std::string last_codon = extended.substr(extended.length() - 3, 3);
                    // Reverse to check (we collected backwards)
                    std::reverse(last_codon.begin(), last_codon.end());
                    if (last_codon == "TAA" || last_codon == "TAG" || last_codon == "TGA") {
                        return bp_count;  // Found stop codon
                    }
                }
                
                if (bp_count >= max_search) return bp_count;
                
                q.push({in[i], extended.length() > 100 ? extended.substr(extended.length() - 100) : extended});
                break;  // Only follow one path (greedy)
            }
        }
    }
    
    return bp_count;  // No stop found within search range
}

// Check if a profile's length range is compatible with available space
// CRITICAL GEOMETRY:
//   UPSTREAM:   [START]--gene-->[STOP] <--D-- [REPEAT]
//   DOWNSTREAM: [REPEAT] --D--> [START]--gene-->[STOP]
// 
// min_bp/max_bp already encode the -15%/+25% tolerance from LENG (see buckets.h).
// UPSTREAM: Gene extends forward, available space = D
//   Constraint: D ∈ [min_bp + 100, max_bp + 100]
// DOWNSTREAM: Gene extends away, no constraint
bool CasWorkflow::IsProfileCompatibleWithDistance(
    const HMMProfiles::ProfileSize& profile, int distance_from_repeat,
    SearchDirection direction) {
    
    if (direction == SearchDirection::DOWNSTREAM) {
        return true;  // Gene extends away from repeat
    }
    
    // UPSTREAM: use min_bp/max_bp directly (already ±15%/+25% of LENG)
    // +100 accounts for intergenic gap between gene end and repeat
    double min_valid = profile.min_bp + 100.0;
    double max_valid = profile.max_bp + 100.0;
    
    if (distance_from_repeat < min_valid || distance_from_repeat > max_valid) {
        return false;
    }
    
    return true;
}

std::vector<StartCodonCandidate> CasWorkflow::FindStartCodonCandidates(
    uint64_t repeat_node, int min_dist, int max_dist, int max_candidates,
    SearchDirection direction) {
    std::vector<StartCodonCandidate> candidates;
    std::set<uint64_t> visited;
    std::queue<std::pair<uint64_t, int>> q;

    q.push({repeat_node, 0});
    visited.insert(repeat_node);

    // Distance-stratified BFS: divide [min_dist, max_dist] into N_BINS equal
    // slices and cap each bin independently.  This prevents the common failure
    // mode in metagenomics graphs where ATG codons from many co-assembled
    // genomes saturate a flat candidate cap within the first few hundred bp,
    // leaving the far distance bins — where the actual cas genes often reside —
    // completely unexplored.
    //
    // We stop when every bin has reached max_per_bin, OR when a node-visit
    // budget (MAX_NODES) is exhausted.  MAX_NODES is set to 50 × max_candidates
    // so the total work scales with the caller's budget, but the BFS now
    // distributes that budget evenly over the full search range.
    const int N_BINS       = 50;
    const int range        = std::max(1, max_dist - min_dist);
    const int max_per_bin  = std::max(1, max_candidates / N_BINS);
    const int MAX_NODES    = max_candidates * 50;

    std::vector<int> bin_fill(N_BINS, 0);
    int full_bins    = 0;      // bins that have reached max_per_bin
    int nodes_visited = 0;

    while (!q.empty() && full_bins < N_BINS && nodes_visited < MAX_NODES) {
        auto [node, dist] = q.front();
        q.pop();
        ++nodes_visited;

        if (dist <= max_dist) {
            int offset = GetStartCodonOffset(node);

            if (offset >= 0) {
                int bp_dist = dist + offset;
                if (bp_dist >= min_dist && bp_dist <= max_dist) {
                    int bin = std::min(N_BINS - 1,
                                      (bp_dist - min_dist) * N_BINS / range);
                    if (bin_fill[bin] < max_per_bin) {
                        constexpr int MIN_ORF_BP = 150;
                        int orf_len = (direction == SearchDirection::DOWNSTREAM)
                            ? EstimateORFLength(node, offset, 300)
                            : EstimateORFLengthReverse(node, offset, 300);
                        if (orf_len >= MIN_ORF_BP) {
                            candidates.push_back({node, bp_dist, offset, orf_len});
                            ++bin_fill[bin];
                            if (bin_fill[bin] == max_per_bin) {
                                ++full_bins;
                            }
                        }
                    }
                }
            }
        }

        if (dist < max_dist) {
            uint64_t edges[4];
            int edge_count;

            if (direction == SearchDirection::DOWNSTREAM) {
                edge_count = sdbg_.OutgoingEdges(node, edges);
            } else {
                edge_count = sdbg_.IncomingEdges(node, edges);
            }

            for (int i = 0; i < edge_count; ++i) {
                if (sdbg_.IsValidEdge(edges[i]) && !visited.count(edges[i])
                    && (cycle_nodes_.empty() || !cycle_nodes_[edges[i]])) {
                    q.push({edges[i], dist + 1});
                    visited.insert(edges[i]);
                }
            }
        }
    }
    return candidates;
}

std::vector<StartCodonCandidate> CasWorkflow::FindStartCodonCandidatesFromNode(
    uint64_t origin_node, int min_dist, int max_dist, int max_candidates,
    SearchDirection direction) {
    std::vector<StartCodonCandidate> candidates;
    std::set<uint64_t> visited;
    std::queue<std::pair<uint64_t, int>> q;
    
    q.push({origin_node, 0});
    visited.insert(origin_node);
    
    while (!q.empty() && static_cast<int>(candidates.size()) < max_candidates) {
        auto [node, dist] = q.front();
        q.pop();
        
        if (dist >= min_dist && dist <= max_dist) {
            // Both directions search for START codons
            int offset = GetStartCodonOffset(node);
            
            if (offset >= 0) {
                constexpr int MIN_ORF_BP = 120;
                int orf_len = (direction == SearchDirection::DOWNSTREAM)
                    ? EstimateORFLength(node, offset, 300)
                    : EstimateORFLengthReverse(node, offset, 300);
                if (orf_len >= MIN_ORF_BP) {
                    candidates.push_back({node, dist + offset, offset, orf_len});
                }
            }
        }
        
        if (dist < max_dist) {
            uint64_t edges[4];
            int edge_count;
            
            // Direction-aware edge selection
            if (direction == SearchDirection::DOWNSTREAM) {
                edge_count = sdbg_.OutgoingEdges(node, edges);
            } else {
                edge_count = sdbg_.IncomingEdges(node, edges);
            }
            
            for (int i = 0; i < edge_count; ++i) {
                if (sdbg_.IsValidEdge(edges[i]) && !visited.count(edges[i])
                    && (cycle_nodes_.empty() || !cycle_nodes_[edges[i]])) {
                    q.push({edges[i], dist + 1});
                    visited.insert(edges[i]);
                }
            }
        }
    }
    return candidates;
}
