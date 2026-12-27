#include "config/settings.h"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <thread>

#include "config/system_info.h"
#include "config/text.h"
#include "config/value_parser.h"

namespace mcaat {

namespace fs = std::filesystem;

namespace {

constexpr size_t kMaxInputFiles = 2;

using Text = const std::string&;
using Setter = void (*)(Settings& settings, Text name, Text value);

void SetInputFileList(Settings& settings, Text, Text value) {
    std::string list = value;
    std::replace_if(list.begin(), list.end(), [](char c) { return c == ',' || c == ';'; }, ' ');
    settings.SetInputFiles(SplitWords(list));
}

void SetThreads(Settings& settings, Text name, Text value) {
    settings.threads = ParseCount(name, value, 1);
}

const std::map<std::string, Setter> kSetters = {
    {"input-files", SetInputFileList},
    {"graph", [](Settings& s, Text, Text value) { s.graph_input = value; }},
    {"ram", [](Settings& s, Text name, Text value) { s.ram = ParseMemoryGb(name, value); }},
    {"threads", SetThreads},
    {"thread", SetThreads},
    {"output-folder", [](Settings& s, Text, Text value) { s.output_folder = value; }},
    {"graph-folder", [](Settings& s, Text, Text value) { s.graph_folder = value; }},
    {"cycles-folder", [](Settings& s, Text, Text value) { s.cycles_folder = value; }},
    {"output-file", [](Settings& s, Text, Text value) { s.output_file = value; }},
    {"cycle-max-length",
     [](Settings& s, Text name, Text value) {
         s.cycle_finder_settings.cycle_max_length = ParseLength(name, value);
     }},
    {"cycle-min-length",
     [](Settings& s, Text name, Text value) {
         s.cycle_finder_settings.cycle_min_length = ParseLength(name, value);
     }},
    {"threshold-multiplicity",
     [](Settings& s, Text name, Text value) {
         s.cycle_finder_settings.threshold_multiplicity = ParseCount(name, value);
     }},
    {"low-abundance",
     [](Settings& s, Text name, Text value) {
         s.cycle_finder_settings.low_abundance = ParseBool(name, value);
     }},
    {"autoclean", [](Settings& s, Text name, Text value) { s.autoclean = ParseBool(name, value); }},
    {"spacer-min-length",
     [](Settings& s, Text name, Text value) {
         s.dna_sequence_settings.spacer_min_length = ParseLength(name, value);
     }},
    {"spacer-max-length",
     [](Settings& s, Text name, Text value) {
         s.dna_sequence_settings.spacer_max_length = ParseLength(name, value);
     }},
    {"repeat-min-length",
     [](Settings& s, Text name, Text value) {
         s.dna_sequence_settings.repeat_min_length = ParseLength(name, value);
     }},
    {"repeat-max-length",
     [](Settings& s, Text name, Text value) {
         s.dna_sequence_settings.repeat_max_length = ParseLength(name, value);
     }},
};

SettingCheck CheckInputFiles(const std::string& input_files) {
    const std::vector<std::string> files = SplitWords(input_files);
    std::string missing;
    for (const std::string& file : files) {
        if (!fs::exists(file)) missing += " " + file;
    }
    if (!missing.empty()) return {false, "File(s) not found:" + missing};
    if (files.empty() || files.size() > kMaxInputFiles) {
        return {false, "One or two input files are required, got " + std::to_string(files.size())};
    }
    return {true, input_files};
}

SettingCheck CheckInputGraph(const std::string& graph_input) {
    const std::string info_file = GraphPrefixOf(graph_input) + ".sdbg_info";
    if (fs::exists(info_file)) return {true, graph_input};
    return {false, "No SDBG graph found at " + graph_input + " (expected file " + info_file + ")"};
}

SettingCheck InvalidValue(const std::string& shown, const std::string& reason) {
    return {false, "Value " + shown + " is invalid (" + reason + ")"};
}

SettingCheck CheckRam(double ram_gb) {
    std::ostringstream shown;
    shown << std::fixed << std::setprecision(2) << ram_gb << " GB";
    const double total_gb = TotalSystemRamGb();
    const bool fits = total_gb <= 0.0 || ram_gb <= total_gb;
    if (ram_gb >= kMinRamGb && fits) return {true, shown.str()};
    return InvalidValue(shown.str(), fits ? "must be at least 1 GB" : "exceeds the system memory");
}

SettingCheck CheckThreads(size_t threads, size_t max_threads) {
    const std::string shown = std::to_string(threads);
    if (threads > 0 && (max_threads == 0 || threads <= max_threads)) {
        return {true, shown + " thread(s)"};
    }
    return InvalidValue(shown, "must be between 1 and " + std::to_string(max_threads));
}

SettingCheck CheckRange(int low, int high) {
    const std::string range = std::to_string(low) + "-" + std::to_string(high);
    if (low <= high) return {true, range};
    return {false, "Minimum is greater than maximum: " + range};
}

}  // namespace

size_t Settings::MaxThreads() const {
    return std::thread::hardware_concurrency();
}

std::string Settings::GraphPrefix() const {
    return graph_input.empty() ? graph_folder + kGraphFileStem : GraphPrefixOf(graph_input);
}

std::map<std::string, SettingCheck> Settings::ValidateSettings() const {
    const CycleFinderSettings& cycle = cycle_finder_settings;
    const DnaSequenceSettings& dna = dna_sequence_settings;
    std::map<std::string, SettingCheck> checks = {
        {"RAM", CheckRam(ram)},
        {"Threads", CheckThreads(threads, MaxThreads())},
        {"Output Folder",
         {!output_folder.empty(), output_folder.empty() ? "Invalid output folder" : output_folder}},
        {"Cycle Length", CheckRange(cycle.cycle_min_length, cycle.cycle_max_length)},
        {"Spacer Length", CheckRange(dna.spacer_min_length, dna.spacer_max_length)},
        {"Repeat Length", CheckRange(dna.repeat_min_length, dna.repeat_max_length)},
    };
    if (graph_input.empty()) {
        checks["Input Files"] = CheckInputFiles(input_files);
    } else {
        checks["Input Graph"] = CheckInputGraph(graph_input);
    }
    return checks;
}

std::string Settings::ReportInvalidSettings() const {
    std::string invalid_names;
    for (const auto& [name, check] : ValidateSettings()) {
        if (check.valid) continue;
        invalid_names += (invalid_names.empty() ? "" : ", ") + name;
        std::cerr << "  [✗] " << name << ": " << check.text << "\n";
    }
    return invalid_names;
}

void Settings::SetInputFiles(const std::vector<std::string>& files) {
    input_files.clear();
    for (size_t i = 0; i < files.size(); ++i) {
        input_files += (i == 0 ? "" : " ") + files[i];
    }
}

bool Settings::Assign(const std::string& key, const std::string& value,
                      const std::string& shown_name) {
    const auto setter = kSetters.find(key);
    if (setter == kSetters.end()) return false;
    setter->second(*this, shown_name, value);
    return true;
}

bool Settings::LoadFromFile(const std::string& path) {
    std::ifstream in(path);
    if (!in) {
        std::cerr << "Could not open settings file: " << path << "\n";
        return false;
    }
    const KeyValueSyntax syntax{{"#", "//"}, " \t\n\r\f\v"};
    for (const auto& [key, value] : ReadKeyValues(in, syntax)) {
        // Only a warning, so that files written for a newer version still load.
        if (!Assign(key, value, key)) {
            std::cerr << "Warning: unknown key '" << key << "' in settings file " << path << "\n";
        }
    }
    return true;
}

std::string GraphPrefixOf(const std::string& graph_path) {
    return fs::is_directory(graph_path) ? graph_path + kGraphFileStem : graph_path;
}

}  // namespace mcaat
