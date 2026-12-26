#ifndef CAS_WORKFLOW_H
#define CAS_WORKFLOW_H

#include <vector>
#include <string>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <set>
#include <cstdint>
#include <cmath>
#include "sdbg/sdbg.h"
#include "mcaat/cas/profile.h"
#include "mcaat/cas/buckets.h"
#include "mcaat/cas/cas_types.h"
#include "mcaat/cas/filtered_array.h"


class CasWorkflow {
public:
    CasWorkflow(SDBG& sdbg, const std::string& profiles_dir, const std::string& rules_csv_path);
    void ApplySensitivityMode(bool enabled = true);
    
    // Detect cassettes on BOTH sides of repeat (upstream + downstream)
    std::vector<CasCassette> DetectAllCassettes(uint64_t repeat_node);
    
    // Detect cassettes for all repeat nodes from cycles_map (raw cycles — legacy)
    std::unordered_map<uint64_t, std::vector<CasCassette>> DetectAllCassettes(
        const std::unordered_map<uint64_t, std::vector<std::vector<uint64_t>>>& cycles_map);
    
    // Detect cassettes using POST-PROCESSED filtered arrays
    // Uses repeat_path.front() for UPSTREAM, repeat_path.back() for DOWNSTREAM
    // All repeat + spacer nodes are blocked so BFS cannot enter those regions
    std::vector<std::pair<std::string, std::vector<CasCassette>>> DetectAllCassettesFromFiltered(
        const std::vector<CRISPRPostProcessor::FilteredArray>& filtered_arrays);
    
    // Detect cassette in a specific direction (internal method, also exposed for testing)
    CasCassette DetectCassette(uint64_t repeat_node, SearchDirection direction);
    
    // Legacy method - detects only downstream (for backwards compatibility)
    std::vector<DetectedCasGene> DetectCasGenes(uint64_t repeat_node);

    void SetParams(const CasWorkflowParams& params) { params_ = params; }
    const CasWorkflowParams& GetParams() const { return params_; }
    const std::vector<HMMProfiles::ProfileSize>& GetProfiles() const { return profiles_; }

private:
    struct WorkflowTuning {
        int first_gene_search_max_bp = 15000;
        int bfs_max_candidates = 10000;
        // Cassette geometry: keep gaps tight (2 kbp) to avoid roping in
        // neighbouring operons, but allow a slightly larger overall span and
        // mild overlap so HD-domain inserts and compact archaeal operons aren't
        // truncated.
        int max_cassette_bp = 40000;
        int intergenic_min_bp = -100;
        int intergenic_max_bp = 2000;
        int max_genes = 10;
        int first_gene_bins = 50;
        int profile_window_count = 50;
        double shallow_threshold = 0.05;
        double phase1_high_confidence = 1.2;
        double phase2_high_confidence = 0.85;
    };

    SDBG& sdbg_;
    std::string profiles_dir_;
    CasWorkflowParams params_;
    WorkflowTuning tuning_;
    bool sensitivity_mode_ = false;
    std::vector<HMMProfiles::ProfileSize> profiles_;
    
    // Rules loaded from _rules.csv
    std::vector<CasTypeRule> type_rules_;
    
    // First-gene profile INDICES (not filenames) - all profiles that can start a cassette
    std::vector<size_t> first_gene_profile_indices_;
    
    // First-gene REPRESENTATIVES: one (longest) profile per family for fast initial scan
    // Format: (profile_index, family_name)
    std::vector<std::pair<size_t, std::string>> first_gene_representatives_;
    
    // Map: profile index -> which type rules use this as first gene
    std::map<size_t, std::vector<std::string>> first_gene_to_types_;
    
    // Profiles storage - loaded lazily with mutex protection
    mutable std::vector<Profile> loaded_profiles_;
    mutable std::vector<char> profile_loaded_;  // Track which are loaded (char, not bool — vector<bool> is bit-packed and not thread-safe)
    
    const Profile* GetProfile(size_t profile_index) const;
    
    // Maps gene family -> list of profile indices for that family
    std::map<std::string, std::vector<size_t>> family_to_profiles_;
    
    // HMM score cache: (start_node, profile_index, offset) -> DetectedCasGene
    // Eliminates redundant HMM computations across overlapping search windows
    mutable std::map<std::tuple<uint64_t, size_t, int>, DetectedCasGene> score_cache_;
    
    // Bitvector of cycle/spacer nodes to skip during BFS traversals
    std::vector<bool> cycle_nodes_;
    
    std::string GetNodeSequence(uint64_t node_id);
    bool HasStartCodon(uint64_t node_id);
    int GetStartCodonOffset(uint64_t node_id);
    bool HasStopCodon(uint64_t node_id);
    int GetStopCodonOffset(uint64_t node_id);
    int EstimateORFLength(uint64_t start_node, int start_offset, int max_search);
    int EstimateORFLengthReverse(uint64_t stop_node, int stop_offset, int max_search);
    bool IsProfileCompatibleWithDistance(const HMMProfiles::ProfileSize& profile, int distance_from_repeat, SearchDirection direction);

    // Returns the acceptable incomplete-alignment score threshold for a profile.
    // Large profiles (LENG > 500) get a lower threshold: banded Viterbi often
    // drifts on multi-domain proteins and fails to consume the full HMM.
    // Highly divergent signature subunits (cas8a, cas8c, cas9, cas10d, csc1,
    // csc2, cas12k) get the most lenient threshold: these families have very
    // low conservation per HMM position even on true homologs.
    double PartialScoreThreshold(size_t profile_index) const {
        if (profile_index < profiles_.size()) {
            const auto& prof = profiles_[profile_index];
            // Per-family override (extracted lazily from the filename)
            std::string fam = ExtractGeneFamily(prof.filename);
            // Divergent large subunits and Class-2 effectors
            static const std::set<std::string> divergent_families = {
                "cas8a", "cas8a1", "cas8a2", "cas8a3", "cas8a4", "cas8a5",
                "cas8a6", "cas8a7", "cas8a8", "cas8a9",
                "cas8b", "cas8b1", "cas8b2", "cas8b3", "cas8b4", "cas8b5",
                "cas8b6", "cas8b7", "cas8b8", "cas8b9", "cas8b10", "cas8b11",
                "cas8b12", "cas8b13",
                "cas8c", "cas8e", "cas8f", "cas8u1", "cas8u2",
                "cas9", "cas10", "cas10d", "cas12k",
                "csc1", "csc1gr5", "csc2", "csc2gr7",
                "csm5", "csm5gr7", "csx10gr5", "csx19"
            };
            if (divergent_families.count(fam)) return 0.10;
            size_t leng = prof.leng;
            if (leng > 800) return 0.20;
            if (leng > 500) return 0.25;
        }
        return 0.40;
    }

    // Soft AA-length tolerance: hard-reject only if the alignment is wildly
    // out of bounds; near-miss alignments are returned with a demoted score
    // so the cassette walk does not abort on a single short/long gene.
    // Returns 1.0 if AA length is fully in bounds, a multiplicative penalty
    // in (0,1) if borderline, and 0.0 if it should be rejected outright.
    double AALengthPenalty(size_t profile_index, int aa_len) const {
        if (profile_index >= profiles_.size()) return 1.0;
        const auto& prof = profiles_[profile_index];
        int lo = prof.min_aa;
        int hi = prof.max_aa;
        if (aa_len >= lo && aa_len <= hi) return 1.0;
        // Hard reject: <50% of min or >150% of max
        if (aa_len < lo / 2 || aa_len > (hi * 3) / 2) return 0.0;
        // Borderline: demote by 15%
        return 0.85;
    }
    
    std::vector<StartCodonCandidate> FindStartCodonCandidates(
        uint64_t repeat_node, int min_dist, int max_dist, int max_candidates,
        SearchDirection direction);
    
    std::vector<StartCodonCandidate> FindStartCodonCandidatesFromNode(
        uint64_t origin_node, int min_dist, int max_dist, int max_candidates,
        SearchDirection direction);
    
    DetectedCasGene ScoreStartNodeWithProfile(
        uint64_t start_node, int distance_from_repeat, int start_codon_offset,
        size_t profile_index, SearchDirection direction,
        bool skip_distance_check = false);
    
    // PROGRESSIVE DEPTH: Quick shallow scan to reject non-promising candidates
    double ScoreStartNodeShallow(
        uint64_t start_node, int start_codon_offset,
        size_t profile_index, SearchDirection direction);
    
    DetectedCasGene ScoreStartNodeWithAllProfiles(
        uint64_t start_node, int distance_from_repeat, int start_codon_offset,
        SearchDirection direction);
    
    // Score with only profiles matching expected families (rule-guided phase)
    DetectedCasGene ScoreStartNodeWithExpectedFamilies(
        uint64_t start_node, int distance_from_repeat, int start_codon_offset,
        const std::set<std::string>& expected_families, SearchDirection direction);
    
    // Score with all profiles but exclude already-detected families (exploratory phase)
    DetectedCasGene ScoreStartNodeExploratory(
        uint64_t start_node, int distance_from_repeat, int start_codon_offset,
        const std::set<std::string>& detected_families, SearchDirection direction);
    
    // MULTI-PROFILE SCORING: Score ONE candidate against ALL specified profiles
    // in a single graph traversal. Returns vector of (profile_idx, DetectedCasGene) pairs.
    std::vector<std::pair<size_t, DetectedCasGene>> ScoreStartNodeMultiProfile(
        uint64_t start_node, int distance_from_repeat, int start_codon_offset,
        const std::vector<std::pair<size_t, std::string>>& profile_family_pairs,  // (profile_idx, family)
        SearchDirection direction);
    
    // Build family-to-profiles index on startup
    void BuildFamilyIndex();
    
    // Load rules from _rules.csv
    void LoadRulesFromCSV(const std::string& rules_csv_path);
    
    // Build first-gene profile index from rules
    void BuildFirstGeneIndex();
    
    // Score with ONLY the first-gene profiles (from rules) - UPSTREAM
    DetectedCasGene ScoreStartNodeWithFirstGeneProfiles(
        uint64_t start_node, int distance_from_repeat, int start_codon_offset,
        SearchDirection direction);
    
    // Score with first-gene profiles using shallow pre-filtering - DOWNSTREAM only
    DetectedCasGene ScoreStartNodeWithFirstGeneProfilesDownstream(
        uint64_t start_node, int distance_from_repeat, int start_codon_offset,
        SearchDirection direction);
    
    // Get profile indices for genes in a specific type
    std::vector<size_t> GetProfileIndicesForType(const std::string& type_class) const;
    
    // Score how well a set of detected gene families matches a candidate type
    // Returns: pair<interference_matches, total_matches>
    std::pair<int, int> ScoreTypeMatch(
        size_t type_idx, const std::set<std::string>& detected_families) const;
    
    // Find all candidate types that could match a set of detected gene families
    std::vector<size_t> FindCandidateTypes(
        const std::set<std::string>& detected_families) const;
    
    // Narrow candidate types based on a newly detected gene family
    std::vector<size_t> NarrowCandidateTypesByFamily(
        const std::vector<size_t>& candidate_type_indices,
        const std::string& detected_family) const;
    
    // Type-driven detection: test a single type hypothesis
    TypeHypothesisResult DetectCassetteForType(
        const std::vector<StartCodonCandidate>& candidates,
        const CasTypeRule& rule,
        SearchDirection direction);
    
    // Get all profile indices for a type (mandatory + accessory)
    std::vector<std::pair<size_t, bool>> GetTypeProfiles(const CasTypeRule& rule) const;
};

#endif // CAS_WORKFLOW_H
