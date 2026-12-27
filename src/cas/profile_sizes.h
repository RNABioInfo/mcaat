#ifndef MCAAT_CAS_PROFILE_SIZES_H_
#define MCAAT_CAS_PROFILE_SIZES_H_

#include <string>
#include <vector>

namespace mcaat {

/// Length of a profile and the gene lengths that it accepts (-15% to +25%).
struct ProfileSize {
    std::string filename;  ///< name of the .hmm file in the folder
    int length;            ///< number of match states
    int min_aa;            ///< shortest protein
    int max_aa;            ///< longest protein
    int min_bp;            ///< shortest gene
    int max_bp;            ///< longest gene
};

/// Sizes of the .hmm files in a folder, shortest first. Leaves out files without a length.
/// Empty if the folder does not exist.
std::vector<ProfileSize> LoadProfileSizes(const std::string& profiles_dir);

}  // namespace mcaat

#endif  // MCAAT_CAS_PROFILE_SIZES_H_
