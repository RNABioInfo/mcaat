#include "cas/profile_library.h"

#include <algorithm>

namespace mcaat {

namespace {

/// Large subunits and Class 2 effectors: even true homologs share few positions with them.
const std::set<std::string> kDivergentFamilies = {
    "cas8a",   "cas8a1", "cas8a2",  "cas8a3",   "cas8a4",  "cas8a5",  "cas8a6", "cas8a7",  "cas8a8",
    "cas8a9",  "cas8b",  "cas8b1",  "cas8b2",   "cas8b3",  "cas8b4",  "cas8b5", "cas8b6",  "cas8b7",
    "cas8b8",  "cas8b9", "cas8b10", "cas8b11",  "cas8b12", "cas8b13", "cas8c",  "cas8e",   "cas8f",
    "cas8u1",  "cas8u2", "cas9",    "cas10",    "cas10d",  "cas12k",  "csc1",   "csc1gr5", "csc2",
    "csc2gr7", "csm5",   "csm5gr7", "csx10gr5", "csx19"};

// The banded alignment drifts on long multi-domain proteins, so they need lower thresholds.
constexpr int kLongProfile = 500;
constexpr int kVeryLongProfile = 800;
constexpr double kDivergentThreshold = 0.10;
constexpr double kVeryLongThreshold = 0.20;
constexpr double kLongThreshold = 0.25;
constexpr double kDefaultThreshold = 0.40;

/// Factor for the score of a protein that is a little too short or too long.
constexpr double kBorderlineLengthPenalty = 0.85;

}  // namespace

ProfileLibrary::ProfileLibrary(const std::string& profiles_dir)
    : profiles_dir_(profiles_dir),
      sizes_(LoadProfileSizes(profiles_dir)),
      loaded_profiles_(sizes_.size()),
      profile_loaded_(sizes_.size(), false) {
    for (size_t i = 0; i < sizes_.size(); ++i) {
        family_to_profiles_[ExtractGeneFamily(sizes_[i].filename)].push_back(i);
    }
}

void ProfileLibrary::Preload(const std::vector<size_t>& first_indices) {
    for (const size_t index : first_indices) {
        if (LoadProfile(index)) profile_loaded_[index] = true;
    }

    // Each iteration loads only its own profile. A number that cannot be read in a file ends the
    // program here, because the exception cannot leave the parallel region.
#pragma omp parallel for schedule(dynamic)
    for (size_t index = 0; index < sizes_.size(); ++index) {
        EnsureLoaded(index);
    }
}

const HmmProfile* ProfileLibrary::Profile(size_t profile_index) const {
    if (profile_index >= loaded_profiles_.size()) return nullptr;
    EnsureLoaded(profile_index);
    const HmmProfile& profile = loaded_profiles_[profile_index];
    return profile.Length() > 0 ? &profile : nullptr;
}

std::vector<FamilyProfile> ProfileLibrary::SelectLongestProfiles(
    const std::set<std::string>& families) const {
    std::vector<FamilyProfile> longest_profiles;
    for (const std::string& family : families) {
        const auto found = family_to_profiles_.find(family);
        if (found == family_to_profiles_.end()) continue;
        const auto longest = std::max_element(
            found->second.begin(), found->second.end(),
            [&](size_t a, size_t b) { return sizes_[a].length < sizes_[b].length; });
        longest_profiles.push_back({*longest, family});
    }
    return longest_profiles;
}

double ProfileLibrary::PartialScoreThreshold(size_t profile_index) const {
    if (profile_index >= sizes_.size()) return kDefaultThreshold;
    const ProfileSize& size = sizes_[profile_index];
    if (kDivergentFamilies.count(ExtractGeneFamily(size.filename)) > 0) return kDivergentThreshold;
    if (size.length > kVeryLongProfile) return kVeryLongThreshold;
    if (size.length > kLongProfile) return kLongThreshold;
    return kDefaultThreshold;
}

double ProfileLibrary::AaLengthPenalty(size_t profile_index, int protein_length) const {
    if (profile_index >= sizes_.size()) return 1.0;
    const ProfileSize& size = sizes_[profile_index];
    if (protein_length >= size.min_aa && protein_length <= size.max_aa) return 1.0;
    // Below half of the lower or above 1.5 times the upper limit.
    if (protein_length < size.min_aa / 2 || protein_length > size.max_aa * 3 / 2) return 0.0;
    return kBorderlineLengthPenalty;
}

bool ProfileLibrary::LoadProfile(size_t profile_index) const {
    return loaded_profiles_[profile_index].LoadFromFile(profiles_dir_ + "/" +
                                                        sizes_[profile_index].filename);
}

void ProfileLibrary::EnsureLoaded(size_t profile_index) const {
    // Preload() has read all profiles before the parallel searches start, so this first check
    // never sees a write of another thread there.
    if (profile_loaded_[profile_index]) return;
#pragma omp critical(profile_load)
    {
        // Another thread may have read the profile while this one waited.
        if (!profile_loaded_[profile_index]) {
            LoadProfile(profile_index);
            profile_loaded_[profile_index] = true;
        }
    }
}

}  // namespace mcaat
