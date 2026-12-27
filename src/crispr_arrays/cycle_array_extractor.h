#ifndef MCAAT_CRISPR_ARRAYS_CYCLE_ARRAY_EXTRACTOR_H_
#define MCAAT_CRISPR_ARRAYS_CYCLE_ARRAY_EXTRACTOR_H_

#include <string>
#include <unordered_map>
#include <vector>

#include "sdbg/sdbg.h"

#include "graph/graph_types.h"

namespace mcaat {

/// Extracts arrays directly from groups of cycles: the nodes shared by all cycles of a start
/// node are the repeat. The commands use ArrayBuilder, which also completes the repeats.
class CycleArrayExtractor {
  public:
    /// The arrays found in all groups of cycles.
    struct Result {
        /// Repeat -> spacers.
        std::unordered_map<std::string, std::vector<std::string>> spacers_by_repeat;
        int spacer_count = 0;  ///< includes arrays that a later one with the same repeat replaced
    };

    /// Keeps references to both arguments.
    CycleArrayExtractor(const SDBG& sdbg, const CycleMap& cycles) : sdbg_(sdbg), cycles_(cycles) {}

    /// Leaves out groups that do not look like an array.
    Result ExtractArrays() const;

    /// Writes the arrays as text and returns the number of spacers.
    /// Throws std::runtime_error when the file cannot be written.
    int WriteToFile(const std::string& path) const;

  private:
    std::string FindRepeat(const std::vector<NodePath>& cycles) const;
    std::vector<std::string> FindSpacers(const std::vector<NodePath>& cycles,
                                         const std::string& repeat) const;

    const SDBG& sdbg_;
    const CycleMap& cycles_;
};

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_CYCLE_ARRAY_EXTRACTOR_H_
