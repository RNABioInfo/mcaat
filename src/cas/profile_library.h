#ifndef MCAAT_CAS_PROFILE_LIBRARY_H_
#define MCAAT_CAS_PROFILE_LIBRARY_H_

#include <cstddef>
#include <map>
#include <set>
#include <string>
#include <vector>

#include "cas/cas_types.h"
#include "cas/hmm_profile.h"
#include "cas/profile_sizes.h"

namespace mcaat {

/// Gene family -> indices of its profiles.
using FamilyProfiles = std::map<std::string, std::vector<size_t>>;

/// The HMM profiles of a run, indexed by gene family, with their score and length limits.
class ProfileLibrary {
  public:
    /// Reads the sizes of all profiles in the folder. The profiles are loaded on demand.
    explicit ProfileLibrary(const std::string& profiles_dir);

    /// Sizes of all profiles, shortest first. The position is the profile index.
    const std::vector<ProfileSize>& Sizes() const { return sizes_; }

    /// Gene family -> indices of its profiles.
    const FamilyProfiles& Families() const { return family_to_profiles_; }

    /// Reads all profile files, so that parallel loops never wait for a load.
    /// The profiles in first_indices are read first.
    void Preload(const std::vector<size_t>& first_indices);

    /// Returns nullptr for an unknown index or a profile that could not be read.
    const HmmProfile* Profile(size_t profile_index) const;

    /// The longest profile of each family. Families without a profile are left out.
    std::vector<FamilyProfile> SelectLongestProfiles(const std::set<std::string>& families) const;

    /// Lowest normalized score at which an incomplete alignment to the profile counts.
    double PartialScoreThreshold(size_t profile_index) const;

    /// Factor for the score of a protein with this number of amino acids: 1 inside the length
    /// limits of the profile, less than 1 near them, and 0 if the protein must be rejected.
    double AaLengthPenalty(size_t profile_index, int protein_length) const;

  private:
    bool LoadProfile(size_t profile_index) const;
    void EnsureLoaded(size_t profile_index) const;

    std::string profiles_dir_;
    std::vector<ProfileSize> sizes_;
    FamilyProfiles family_to_profiles_;
    mutable std::vector<HmmProfile> loaded_profiles_;

    /// Uses char because `vector<bool>` is not thread-safe.
    mutable std::vector<char> profile_loaded_;
};

}  // namespace mcaat

#endif  // MCAAT_CAS_PROFILE_LIBRARY_H_
