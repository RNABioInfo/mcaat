#ifndef MCAAT_CRISPR_ARRAY_POST_PROCESSING_H_
#define MCAAT_CRISPR_ARRAY_POST_PROCESSING_H_

#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "mcaat/config/settings.h"

/**
 * PostProcessor: turn the cycles of a run into deduplicated CRISPR arrays.
 *
 * Steps: read and rotate cycles, group them by their first 23-mer, extend the
 * shared repeat, extract spacers, deduplicate spacers, build the consensus
 * repeat of each array, filter by size, write CRISPR_Arrays_<n>.txt.
 */
class PostProcessor {
public:
    explicit PostProcessor(Settings& s) : settings(s) {}

    /// Consensus repeat -> spacers, filled by run_analysis().
    std::map<std::string, std::vector<std::string>> getSystems() const {
        return crispr_arrays;
    }

    /// Read <output_folder>/cycles.txt and write the array files next to it.
    void run_analysis();

private:
    struct SpacerData {
        std::string spacer;
        std::string repeat;
        std::string cycle;
    };
    struct ConsensusArray {
        std::string consensus;
        std::vector<std::pair<std::string, std::string>> entries;  // repeat variant, spacer
    };
    using CycleGroups = std::unordered_map<std::string, std::vector<std::string>>;
    using RepeatToSpacers = std::map<std::string, std::vector<std::string>>;

    static constexpr int GROUP_KMER_SIZE = 23;
    static constexpr int DEDUP_KMER_SIZE = 23;
    static constexpr int TAIL_KMER_SIZE = 22;
    static constexpr int MAX_LINES_PER_FILE = 10000;
    static constexpr double MIN_MEDIAN_SPACER_REPEAT_RATIO = 0.5;

    /// Returns false when the cycles file cannot be opened.
    bool read_cycles(const std::string& input_path, std::vector<std::string>& cycles) const;
    CycleGroups group_by_prefix(const std::vector<std::string>& cycles) const;
    std::vector<SpacerData> extract_spacers(const CycleGroups& groups) const;
    RepeatToSpacers deduplicate_spacers(const std::vector<SpacerData>& spacer_data) const;
    void build_consensus_arrays(const RepeatToSpacers& repeat_to_spacers);
    void write_arrays(const std::string& output_dir) const;

    Settings& settings;
    std::vector<ConsensusArray> consensus_arrays;
    std::map<std::string, std::vector<std::string>> crispr_arrays;
};

#endif  // MCAAT_CRISPR_ARRAY_POST_PROCESSING_H_
