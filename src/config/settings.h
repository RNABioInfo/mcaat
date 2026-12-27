#ifndef MCAAT_CONFIG_SETTINGS_H_
#define MCAAT_CONFIG_SETTINGS_H_

#include <cstddef>
#include <cstdint>
#include <map>
#include <string>
#include <vector>

namespace mcaat {

/// Smallest memory budget that a run accepts.
constexpr double kMinRamGb = 1.0;

/// Every file of a graph starts with this name in its folder.
constexpr char kGraphFileStem[] = "/graph";

/// Result of checking one setting.
struct SettingCheck {
    bool valid = false;  ///< true when the run can use the value
    std::string text;    ///< the value when valid, otherwise what is wrong with it
};

/// Everything a run of the default command can be configured with.
struct Settings {
    std::string input_files;     ///< one or two paths, separated by a space
    std::string graph_input;     ///< folder or prefix of a pre-built graph, skips the build step
    double ram = 0.0;            ///< memory budget in GB, 0 until a default is chosen
    size_t threads = 0;          ///< 0 until a default is chosen
    std::string output_folder;   ///< empty until chosen by command line, settings file or default
    std::string graph_folder;    ///< receives the graph files, by default below the output folder
    std::string cycles_folder;   ///< created for the run, but no stage writes files to it
    std::string output_file;     ///< only recorded in parameters.json, no file gets this name
    std::string benchmark_file;  ///< expected sequences, read only by the diagnostics report
    bool autoclean = true;       ///< remove intermediate graph and cycle files after a run

    /// Limits of the cycle search.
    struct CycleFinderSettings {
        uint64_t threshold_multiplicity = 20;  ///< start nodes need a higher multiplicity
        bool low_abundance = false;  ///< keep edges seen only once: rarer arrays, more false ones
        int cycle_max_length = 100;  ///< in nodes, inclusive
        int cycle_min_length = 46;   ///< in nodes, exclusive
    } cycle_finder_settings;         ///< limits of the cycle search

    /// Limits of repeats and spacers in bp.
    struct DnaSequenceSettings {
        int spacer_min_length = 23;  ///< shortest spacer, before a repeat part is cut off its end
        int spacer_max_length = 50;  ///< longest spacer
        int repeat_min_length = 23;  ///< shortest repeat
        int repeat_max_length = 55;  ///< longest repeat
    } dna_sequence_settings;         ///< limits of repeats and spacers

    /// Number of hardware threads, or 0 when it is unknown.
    size_t MaxThreads() const;

    /// Path prefix of the graph files to load: the given graph, or the one this run builds.
    std::string GraphPrefix() const;

    /// Checks all settings by name without changing anything on disk.
    std::map<std::string, SettingCheck> ValidateSettings() const;

    /// Prints each invalid setting to stderr. Returns their names, empty when all are valid.
    std::string ReportInvalidSettings() const;

    /// Stores the paths of the input files.
    void SetInputFiles(const std::vector<std::string>& files);

    /// Sets the value of one settings-file key. Returns false for an unknown key. Throws
    /// std::runtime_error that mentions shown_name when the value is invalid.
    bool Assign(const std::string& key, const std::string& value, const std::string& shown_name);

    /// Reads a key=value file with the keys that Assign() knows, for example "ram=4G". Ignores
    /// text after `#` or `//`. Underscores in keys count as dashes, an unknown key gives a warning.
    /// Returns false when the file cannot be opened. Throws like Assign().
    bool LoadFromFile(const std::string& path);
};

/// Path prefix of the graph files for a graph given as a folder or as a prefix.
std::string GraphPrefixOf(const std::string& graph_path);

}  // namespace mcaat

#endif  // MCAAT_CONFIG_SETTINGS_H_
