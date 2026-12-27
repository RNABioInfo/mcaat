#ifndef MCAAT_CRISPR_ARRAYS_COVERAGE_FILTER_H_
#define MCAAT_CRISPR_ARRAYS_COVERAGE_FILTER_H_

#include <cstdint>

namespace mcaat {

/// Highest ratio of reference to neighbor multiplicity, rounded down, that is not yet noise.
constexpr uint64_t kMaxRarityRatio = 500;

/// True when the neighbor is too rare to belong to the same array as the reference node.
/// Multiplicity 0 is always too rare. It occurs when low-multiplicity edges are kept.
inline bool IsTooRare(uint64_t reference_multiplicity, uint64_t neighbor_multiplicity) {
    return neighbor_multiplicity == 0 ||
           reference_multiplicity / neighbor_multiplicity > kMaxRarityRatio;
}

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_COVERAGE_FILTER_H_
