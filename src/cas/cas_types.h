#ifndef MCAAT_CAS_CAS_TYPES_H_
#define MCAAT_CAS_CAS_TYPES_H_

#include <cstddef>
#include <cstdint>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "graph/graph_types.h"

namespace mcaat {

/// Bases of one amino acid.
constexpr size_t kCodonLength = 3;

/// Lower than the score of any gene.
constexpr double kLowestScore = -1e9;

/// Extension of the profile files.
constexpr char kHmmExtension[] = ".hmm";

/// Type of a cassette that no rule matches.
constexpr char kUnknownType[] = "Unknown";

/// Stop reason of a cassette that reached the largest span or number of genes.
constexpr char kLimitReached[] = "LIMIT_REACHED";

/// Side of the CRISPR array on which a cassette is searched.
enum class SearchDirection {
    kDownstream,  ///< along the outgoing edges of the graph
    kUpstream     ///< along the incoming edges of the graph
};

/// Search parameters that the user can set.
struct CasWorkflowOptions {
    int first_gene_min_distance = 0;     ///< smallest bp from the array to the first start codon
    int beam_width = 100;                ///< paths kept while a reading frame is followed
    double min_normalized_score = 0.15;  ///< bits per HMM position; rejects random matches
    /// Run the exploratory search if the guided search fails. It always runs if no family is
    /// expected.
    bool allow_exploratory = false;
};

/// Limits of the cassette search. CasWorkflow::ApplySensitivityMode changes them.
struct CasSearchOptions {
    int first_gene_search_max_bp = 15000;  ///< largest bp from the array to the first start codon
    int bfs_max_candidates = 10000;        ///< start codons collected in one graph traversal

    // The gap limit keeps neighbouring operons out. The long span and the allowed overlap keep
    // HD-domain inserts and compact archaeal operons whole.
    int max_cassette_bp = 40000;   ///< span at which the walk stops
    int intergenic_min_bp = -100;  ///< smallest gap between two genes, negative for an overlap
    int intergenic_max_bp = 2000;  ///< largest gap between two genes
    int max_genes = 10;            ///< steps of the walk after the first gene
    int first_gene_bins = 50;  ///< start codons tried for the first gene, spread over the distance
    int profile_window_count = 50;    ///< start codons tried per profile, spread over the distance
    double shallow_threshold = 0.05;  ///< score that the prefilter requires
    double phase1_high_confidence = 1.2;   ///< score that ends the guided search at once
    double phase2_high_confidence = 0.85;  ///< score that ends the exploratory search at once
};

/// One Cas gene on a path through the graph.
struct DetectedCasGene {
    std::string gene_family;                 ///< see ExtractGeneFamily()
    size_t profile_index = SIZE_MAX;         ///< index into ProfileLibrary::Sizes()
    uint64_t start_node = 0;                 ///< node that contains the start codon
    int distance_from_repeat = 0;            ///< bp from the array to the start codon
    int gene_length = 0;                     ///< bp
    double normalized_score = kLowestScore;  ///< bits per HMM position, reduced for unusual lengths
    std::string amino_acids;                 ///< protein without the stop
    NodePath node_path;                      ///< nodes of the reading frame
    bool is_complete = false;                ///< false for the default gene and for partial hits
    bool is_putative = false;                ///< found by the exploratory search
};

/// The Cas genes on one side of an array.
struct CasCassette {
    uint64_t repeat_node = 0;            ///< node of the array where the search began
    std::vector<DetectedCasGene> genes;  ///< in the order of the operon
    int total_distance_bp = 0;           ///< last gene found: start codon distance plus length
    std::string stop_reason_code;        ///< NO_NEXT_GENE, GAP_FAIL or kLimitReached
    std::string detected_type;           ///< such as "I-A", kUnknownType, or empty without genes
    SearchDirection direction = SearchDirection::kDownstream;  ///< side of the array
};

/// Repeat sequence and cassettes of each array.
using ArrayCassettes = std::vector<std::pair<std::string, std::vector<CasCassette>>>;

/// A start codon that opens a long enough reading frame.
struct StartCodonCandidate {
    uint64_t node;  ///< node that contains the codon
    int distance;   ///< bp from the origin of the search to the codon
    int offset;     ///< position of the codon in the node
};

/// A profile and the gene family it belongs to.
struct FamilyProfile {
    size_t profile_index;  ///< index into ProfileLibrary::Sizes()
    std::string family;    ///< see ExtractGeneFamily()
};

/// The gene families that define one CRISPR subtype.
struct CasTypeRule {
    /// Gene families that can take the same place in a cassette.
    using FamilySlot = std::set<std::string>;

    std::string type_class;                      ///< name of the subtype, such as "I-A"
    std::vector<FamilySlot> mandatory_families;  ///< genes that define the subtype
    std::vector<FamilySlot> accessory_families;  ///< genes that can also occur
    int min_mandatory = 1;                       ///< mandatory slots that a cassette has to fill
    int min_genes = 1;                           ///< slots that a cassette has to fill in total
    int db_count = 1;                            ///< verified instances in CRISPRCasDB

    /// The families of all slots.
    std::set<std::string> AllFamilies() const;

    /// True if the family fills a mandatory or accessory slot.
    bool MatchesFamily(const std::string& family) const;

    /// Number of mandatory slots that the families fill.
    int CountMatchedMandatory(const std::set<std::string>& detected_families) const;

    /// Number of mandatory and accessory slots that the families fill.
    int CountMatchedTotal(const std::set<std::string>& detected_families) const;
};

/// Gene family of a profile name: "cas8a1_I-A_1.hmm" -> "cas8a1", "Cas3HD_0_I_1" -> "cas3".
std::string ExtractGeneFamily(const std::string& profile_name);

/// Subtypes in a profile name: "csm3gr7_III-A_III-D_2.hmm" -> {"III-A", "III-D"}.
std::set<std::string> ExtractSubtypeTags(const std::string& profile_name);

}  // namespace mcaat

#endif  // MCAAT_CAS_CAS_TYPES_H_
