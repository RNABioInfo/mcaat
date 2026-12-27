#ifndef MCAAT_CRISPR_ARRAYS_CRISPR_ARRAY_H_
#define MCAAT_CRISPR_ARRAYS_CRISPR_ARRAY_H_

#include <string>
#include <vector>

namespace mcaat {

/// A CRISPR array as sequences.
struct CrisprArray {
    std::string consensus;             ///< repeat, completed by the part found at the spacer ends
    std::string observed_repeat;       ///< repeat as the cycles spell it
    std::vector<std::string> spacers;  ///< different spacers, not in the order of the array
};

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_CRISPR_ARRAY_H_
