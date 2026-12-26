/**
 * @file buckets.h
 * @brief HMM profile size buckets
 *
 * Contains size ranges for all HMM profiles based on LENG values.
 * Size range: -15% to +25% of LENG value
 */

#ifndef INCLUDE_BUCKETS_H_
#define INCLUDE_BUCKETS_H_

#include <string>
#include <vector>

namespace HMMProfiles {

struct ProfileSize {
    std::string filename;
    int leng;       // LENG value from HMM file
    int min_aa;     // Minimum amino acids (-15%)
    int max_aa;     // Maximum amino acids (+25%)
    int min_bp;     // Minimum base pairs (min_aa * 3)
    int max_bp;     // Maximum base pairs (max_aa * 3)
};

/**
 * @brief Load all HMM profiles from a directory
 *
 * Scans directory for .hmm files, reads LENG value from each,
 * calculates min/max bounds, and returns sorted list.
 *
 * @param profiles_dir Path to directory containing .hmm files
 * @param filter_pattern Optional: only load files matching this substring (e.g., "_0_" for primary variants)
 * @return Vector of ProfileSize structs, sorted by LENG (ascending)
 */
std::vector<ProfileSize> LoadProfilesFromDirectory(const std::string& profiles_dir,
                                                          const std::string& filter_pattern = "");

}  // namespace HMMProfiles

#endif  // INCLUDE_BUCKETS_H_
