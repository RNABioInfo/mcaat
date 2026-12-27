#ifndef MCAAT_COMMANDS_DETECT_CAS_COMMAND_H_
#define MCAAT_COMMANDS_DETECT_CAS_COMMAND_H_

#include <string>

namespace mcaat {

/// Inputs, output and limits of one Cas gene detection.
struct DetectCasOptions {
    std::string arrays_dir;    ///< folder with CRISPR_Arrays_*.txt
    std::string graph_path;    ///< folder or prefix of the graph files
    std::string output_dir;    ///< receives CAS_Systems_*.txt
    std::string profiles_dir;  ///< HMM profiles, for example CasFinder-main/profiles
    std::string rules_csv;     ///< subtype rules, for example data/cas_rules.csv
    double min_score = 0.15;   ///< bits per profile position
    int beam_width = 50;       ///< paths kept while a reading frame is followed
    bool sensitivity = false;  ///< fixed values for min_score, beam_width and all search limits

    // Accepted for old config files, but not used: the limits come from CasSearchOptions.
    int intergenic_max = 2000;    ///< bp
    int intergenic_min = -100;    ///< bp, negative allows overlaps
    int max_cassette_bp = 40000;  ///< bp
    int max_genes = 10;           ///< genes per cassette
};

/// Reads a key=value config file and ignores unknown keys. Throws std::runtime_error when it cannot
/// be opened and std::invalid_argument when a number is expected but not found.
DetectCasOptions ParseDetectCasConfigFile(const std::string& path);

/// Entry point of `mcaat detect-cas-genes`. argv[0] is the subcommand name.
int RunDetectCasGenes(int argc, char** argv);

}  // namespace mcaat

#endif  // MCAAT_COMMANDS_DETECT_CAS_COMMAND_H_
