#ifndef SETTINGS_H
#define SETTINGS_H

#include <cstdint>
#include <filesystem>
#include <map>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "sdbg/sdbg.h"

using namespace std;
namespace fs = std::filesystem;

struct Settings {
    std::string input_files; // Path to the input files
    std::string graph_input;  // Path to a pre-built SDBG graph folder (skips build step)
    double ram = 0.0; // Memory budget in GB. Convert with value_parser::gb_to_bytes for libraries that take bytes
    size_t threads = 0; // Number of threads to use
    std::string output_folder; // Output directory path. Empty until chosen by CLI or settings file.
    std::string graph_folder; // Folder for graph data
    std::string cycles_folder; // Folder for cycle data
    std::string output_file; // Path to the main output file
    std::string benchmark_file;
    bool autoclean = true; // Remove intermediate graph/cycle files after a run
    // Sdbg

    struct CycleFinderSettings {
        uint64_t threshold_multiplicity = 20; // Minimum multiplicity threshold
        bool low_abundance = false; // Keep edges seen only once: finds rarer arrays, but also more false ones
        int cycle_max_length = 100; // Maximum length of a cycle
        int cycle_min_length = 46; // Minimum length of a cycle
    } cycle_finder_settings;
    struct DNASequenceSettings {
        int spacer_min_length = 23; // Minimum length of a spacer
        int spacer_max_length = 50; // Maximum length of a spacer
        int repeat_min_length = 23; // Minimum length of a repeat
        int repeat_max_length = 55; // Maximum length of a repeat
    } dna_sequence_settings;

    SDBG* sdbg = nullptr; // Pointer to the SDBG graph

    // Cycles collected by CycleFinder: start_node -> list of cycles (each cycle = ordered node IDs)
    std::unordered_map<uint64_t, std::vector<std::vector<uint64_t>>> cycles;

    Settings() {
        // Defaults are intentionally empty so parse_arguments can apply
        // a timestamp-based default only if neither CLI nor settings file specify the output folder.
        output_folder = "";
        graph_folder = "";
        cycles_folder = "";
        output_file = "";
    }

    // Generate timestamp in YYYY-MM-DD_HH-MM-SS format
    string get_timestamp();

    // Get maximum available threads
    size_t max_threads() const;

    // Path prefix of the graph files to load: the given graph, or the one this run builds
    string graph_prefix() const;

    // Check all settings without changing anything on disk: name -> (valid, value or problem)
    map<string, pair<bool, string>> validate_settings() const;

    // Print each invalid setting to stderr and return their names, empty when all are valid
    string print_settings();

    // Read settings values from a simple key=value file. Lines starting with # or // are ignored.
    // Keys match CLI flag names (dashes); underscore variants are also accepted.
    // Examples:
    // input-files=/path/a.fa /path/b.fa
    // graph=/path/to/graph
    // ram=4G
    // threads=4
    // cycle-max-length=77
    // cycle-min-length=27
    // threshold-multiplicity=20
    // low-abundance=true
    // autoclean=true
    // Returns false when the file cannot be opened. Throws std::runtime_error on an invalid value.
    bool LoadFromFile(const std::string& path);
};

#endif // SETTINGS_H
