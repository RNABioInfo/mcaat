#ifndef MCAAT_CRISPR_ARRAYS_ARRAY_BUILDER_H_
#define MCAAT_CRISPR_ARRAYS_ARRAY_BUILDER_H_

#include <map>
#include <optional>
#include <string>
#include <unordered_map>
#include <vector>

#include "config/settings.h"
#include "crispr_arrays/crispr_array.h"

namespace mcaat {

/// Turns the cycles of a run into CRISPR arrays without duplicate spacers.
///
/// Steps: read the cycles, group them by the k-mer they start with, extend the shared repeat,
/// cut out the spacers, merge spacers that share a k-mer, complete the repeat of each array,
/// drop arrays of implausible size.
class ArrayBuilder {
  public:
    /// The settings must outlive the builder.
    explicit ArrayBuilder(const Settings& settings) : settings_(settings) {}

    /// Reads `<output_folder>/cycles.txt` and writes the array files next to it.
    /// Returns nothing and writes no file when cycles.txt is missing or contains no spacers.
    std::vector<CrisprArray> Run() const;

  private:
    struct Spacer {
        std::string sequence;
        std::string repeat;
    };
    using CycleGroups = std::unordered_map<std::string, std::vector<std::string>>;
    using SpacersByRepeat = std::map<std::string, std::vector<std::string>>;

    std::optional<std::vector<std::string>> ReadCycles(const std::string& path) const;
    CycleGroups GroupByFirstKmer(const std::vector<std::string>& cycles) const;
    std::vector<Spacer> ExtractSpacers(const CycleGroups& groups) const;
    SpacersByRepeat MergeSimilarSpacers(const std::vector<Spacer>& spacers) const;
    CrisprArray BuildArray(const std::string& repeat, std::vector<std::string> spacers) const;
    bool HasPlausibleSize(const CrisprArray& array) const;

    const Settings& settings_;
};

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_ARRAY_BUILDER_H_
