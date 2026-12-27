#ifndef MCAAT_CAS_TYPE_CLASSIFIER_H_
#define MCAAT_CAS_TYPE_CLASSIFIER_H_

#include <cstddef>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "cas/cas_types.h"
#include "cas/profile_library.h"

namespace mcaat {

/// Profile index -> types that the gene can indicate.
using ProfileTypes = std::map<size_t, std::vector<std::string>>;

/// Loads the subtype rules and decides which subtype a set of Cas genes belongs to.
class TypeClassifier {
  public:
    /// Prints a warning and loads no rules if the file is missing. Keeps a reference to library.
    TypeClassifier(const ProfileLibrary& library, const std::string& rules_csv_path);

    /// All rules in the order of the file.
    const std::vector<CasTypeRule>& Rules() const { return type_rules_; }

    /// Profiles of all genes that can start a cassette.
    const std::vector<size_t>& FirstGeneProfiles() const { return first_gene_profile_indices_; }

    /// The longest first-gene profile of each family.
    const std::vector<FamilyProfile>& FirstGeneRepresentatives() const {
        return first_gene_representatives_;
    }

    /// The types of the first-gene profiles. Families common to most types are left out.
    const ProfileTypes& FirstGeneTypes() const { return first_gene_to_types_; }

    /// Best matching type of a finished cassette, or kUnknownType. Without candidate types, all
    /// types with a mandatory gene among the families are candidates.
    std::string ClassifyCassette(const std::vector<DetectedCasGene>& genes,
                                 const std::vector<size_t>& candidate_type_indices,
                                 const std::set<std::string>& detected_families) const;

    /// True if the families contain enough mandatory genes and enough genes for the type.
    bool IsRuleSatisfied(size_t type_index, const std::set<std::string>& detected_families) const;

    /// The candidate types that have the family. Returns all if the family is common to most types.
    std::vector<size_t> NarrowCandidateTypesByFamily(
        const std::vector<size_t>& candidate_type_indices,
        const std::string& detected_family) const;

  private:
    void LoadRulesFromCsv(const std::string& rules_csv_path);
    void BuildFirstGeneIndex();
    void AddFirstGeneType(const std::vector<size_t>& profile_indices,
                          const std::string& type_class);
    std::vector<size_t> FindCandidateTypes(const std::set<std::string>& detected_families) const;
    double ScoreSubtypeTags(const std::vector<DetectedCasGene>& genes,
                            const std::string& type_class) const;

    const ProfileLibrary& library_;
    std::vector<CasTypeRule> type_rules_;
    std::vector<size_t> first_gene_profile_indices_;
    std::vector<FamilyProfile> first_gene_representatives_;
    ProfileTypes first_gene_to_types_;
};

}  // namespace mcaat

#endif  // MCAAT_CAS_TYPE_CLASSIFIER_H_
