#ifndef MCAAT_CAS_CAS_TYPES_H_
#define MCAAT_CAS_CAS_TYPES_H_

#include <cmath>
#include <cstdint>
#include <set>
#include <string>
#include <vector>

// Direction for cassette detection relative to CRISPR repeat
enum class SearchDirection {
    DOWNSTREAM,  // CAS genes after repeat (original behavior)
    UPSTREAM     // CAS genes before repeat (reverse search)
};

struct CasWorkflowParams {
    int FIRST_GENE_MIN_DIST = 0;
    int FIRST_GENE_MAX_DIST = 2500;
    int MAX_START_CANDIDATES = 50000;
    int BEAM_WIDTH = 100;
    double MIN_NORMALIZED_SCORE = 0.15;  // bits per HMM position; rejects random matches
    bool allow_exploratory = false;  // If false, stop when rule-guided search fails (no Phase 2)
};

// Extract base gene family from profile name for deduplication
// New naming convention: "cas3_I_1" -> "cas3", "cas8a1_I-A_1" -> "cas8a1"
// Old naming convention: "Cas3HD_0_I_1" -> "cas3", "Cas1_0_I-A_1" -> "cas1" (normalized)
std::string ExtractGeneFamily(const std::string& profile_name);

// Extract subtype tags embedded in a profile filename.
// Examples:
//   "csm3gr7_III-A_III-D_2.hmm" -> {"III-A", "III-D"}
//   "cas8a1_I-A_1.hmm"           -> {"I-A"}
//   "cas9_II-A_3.hmm"            -> {"II-A"}
//   "cas12k_V-K_1.hmm"           -> {"V-K"}
//   "cas3_I_1.hmm"               -> {} (generic, no subtype)
// Recognised pattern per token: [IVX]+-[A-Z] (e.g. I-A, III-D, V-K).
std::set<std::string> ExtractSubtypeTags(const std::string& profile_name);

struct DetectedCasGene {
    std::string profile_name;
    std::string gene_family;     // Base family for dedup: Cas1, Cas3, Cas8a1...
    size_t profile_index = SIZE_MAX;  // Index into profiles_ array
    uint64_t start_node = 0;
    uint64_t end_node = 0;
    int distance_from_repeat = 0;
    int gene_length = 0;
    double normalized_score = -1e9;
    double bit_score = 0.0;
    double evalue = -1.0;  // E-value from Gumbel EVD (-1 = not computed)
    std::string amino_acids;
    std::vector<uint64_t> node_path;
    bool is_complete = false;
    bool is_putative = false;    // True if found in exploratory phase
};

struct CasCassette {
    uint64_t repeat_node = 0;
    std::vector<DetectedCasGene> genes;
    int total_distance_bp = 0;
    bool reached_limit = false;
    std::string stop_reason_code = "";  // NO_NEXT_GENE | GAP_FAIL | LIMIT_REACHED
    std::string detected_type;   // e.g., "I-A", "I-C", "II-A"
    SearchDirection direction = SearchDirection::DOWNSTREAM;  // Which side of repeat
};

struct StartCodonCandidate {
    uint64_t node;
    int distance;
    int offset;
    int orf_length = 0;  // Pre-computed ORF length for filtering
};

// Result of testing one CRISPR type hypothesis
struct TypeHypothesisResult {
    std::string type_class;
    std::vector<DetectedCasGene> genes;
    double total_score = 0.0;
    int mandatory_found = 0;
    int total_genes = 0;
    int db_count = 1;  // Propagated from CasTypeRule for log-prior scoring
    
    double CassetteScore() const {
        // Matches live scoring in score_candidates lambda:
        // mandatory_found dominates; total_genes breaks ties; 50*log-prior favours common types
        return mandatory_found * 1000.0
             + total_genes    *   10.0
             + 50.0 * std::log(static_cast<double>(db_count) + 1.0);
    }
};

// Rule loaded from _rules.csv (based on XML definitions from MacSyFinder CasFinder)
// CSV format: type_class,mandatory_profiles,accessory_profiles,min_mandatory,min_genes
// mandatory = type-defining genes (at least min_mandatory must be found)
// accessory = optional genes including adaptation (cas1/2/4) and others
struct CasTypeRule {
    std::string type_class;                       // e.g., "I-A", "II-C", "V-A"
    std::vector<std::string> mandatory_genes;     // Type-defining genes (was interference_genes)
    std::vector<std::string> accessory_genes;     // Optional genes (includes adaptation + others)
    
    // Gene families extracted from profile names for family-based matching
    // Each entry is a set of alternative families (e.g., {"cas8a"} or {"cas5", "csc1"})
    std::vector<std::set<std::string>> mandatory_families;
    std::vector<std::set<std::string>> accessory_families;
    
    int min_mandatory = 1;                        // Minimum mandatory genes required
    int min_genes = 1;                            // Minimum total genes required
    int max_genes = 20;                           // Maximum total genes allowed
    int db_count  = 1;                            // Verified instances in CRISPRCasDB (log-prior)
    
    // Check if a detected gene family matches any of the mandatory genes
    bool MatchesMandatoryFamily(const std::string& family) const {
        for (const auto& alt_set : mandatory_families) {
            if (alt_set.count(family) > 0) return true;
        }
        return false;
    }
    
    // Check if a detected gene family matches any of the accessory genes
    bool MatchesAccessoryFamily(const std::string& family) const {
        for (const auto& alt_set : accessory_families) {
            if (alt_set.count(family) > 0) return true;
        }
        return false;
    }
    
    // Backwards compatibility aliases
    bool MatchesInterferenceFamily(const std::string& family) const {
        return MatchesMandatoryFamily(family);
    }
    bool MatchesAdaptationFamily(const std::string& family) const {
        return MatchesAccessoryFamily(family);
    }
    
    // Count how many mandatory gene slots are satisfied by a set of detected families
    int CountMatchedMandatory(const std::set<std::string>& detected_families) const {
        int count = 0;
        for (const auto& alt_set : mandatory_families) {
            for (const auto& fam : alt_set) {
                if (detected_families.count(fam) > 0) {
                    ++count;
                    break;  // This slot is satisfied, move to next
                }
            }
        }
        return count;
    }
    
    // Count how many total gene slots are satisfied
    int CountMatchedTotal(const std::set<std::string>& detected_families) const {
        int count = CountMatchedMandatory(detected_families);
        for (const auto& alt_set : accessory_families) {
            for (const auto& fam : alt_set) {
                if (detected_families.count(fam) > 0) {
                    ++count;
                    break;
                }
            }
        }
        return count;
    }
    
    // Backwards compatibility alias
    int CountMatchedInterference(const std::set<std::string>& detected_families) const {
        return CountMatchedMandatory(detected_families);
    }
    
    // Find position of a gene family in the rule's gene order (mandatory + accessory)
    // Returns -1 if not found
    // Gene order: [mandatory_genes..., accessory_genes...]
    int FindFamilyPosition(const std::string& family) const {
        // Check mandatory first
        for (size_t i = 0; i < mandatory_families.size(); ++i) {
            if (mandatory_families[i].count(family) > 0) {
                return static_cast<int>(i);
            }
        }
        // Then accessory
        for (size_t i = 0; i < accessory_families.size(); ++i) {
            if (accessory_families[i].count(family) > 0) {
                return static_cast<int>(mandatory_families.size() + i);
            }
        }
        return -1;
    }
    
    // Get families that come BEFORE position (for UPSTREAM chaining)
    // Returns set of families at positions 0 to pos-1
    std::set<std::string> GetFamiliesBeforePosition(int pos) const {
        std::set<std::string> result;
        int total_mandatory = static_cast<int>(mandatory_families.size());
        
        for (int i = 0; i < pos; ++i) {
            if (i < total_mandatory) {
                for (const auto& fam : mandatory_families[i]) {
                    result.insert(fam);
                }
            } else {
                int acc_idx = i - total_mandatory;
                if (acc_idx < static_cast<int>(accessory_families.size())) {
                    for (const auto& fam : accessory_families[acc_idx]) {
                        result.insert(fam);
                    }
                }
            }
        }
        return result;
    }
    
    // Get families that come AFTER position (for DOWNSTREAM chaining)
    // Returns set of families at positions pos+1 to end
    std::set<std::string> GetFamiliesAfterPosition(int pos) const {
        std::set<std::string> result;
        int total_mandatory = static_cast<int>(mandatory_families.size());
        int total = total_mandatory + static_cast<int>(accessory_families.size());
        
        for (int i = pos + 1; i < total; ++i) {
            if (i < total_mandatory) {
                for (const auto& fam : mandatory_families[i]) {
                    result.insert(fam);
                }
            } else {
                int acc_idx = i - total_mandatory;
                if (acc_idx < static_cast<int>(accessory_families.size())) {
                    for (const auto& fam : accessory_families[acc_idx]) {
                        result.insert(fam);
                    }
                }
            }
        }
        return result;
    }
};

#endif  // MCAAT_CAS_CAS_TYPES_H_
