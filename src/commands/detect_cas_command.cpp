#include "commands/detect_cas_command.h"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <map>
#include <memory>
#include <optional>
#include <stdexcept>
#include <vector>

#include "sdbg/sdbg.h"

#include "cas/cas_types.h"
#include "cas/cas_workflow.h"
#include "cas/cas_writer.h"
#include "commands/pipeline.h"
#include "config/argument_parser.h"
#include "config/stopwatch.h"
#include "config/text.h"
#include "config/value_parser.h"
#include "crispr_arrays/array_file_reader.h"
#include "crispr_arrays/mapped_array.h"

namespace mcaat {

namespace fs = std::filesystem;

namespace {

constexpr char kUsage[] =
    "\nUsage: mcaat detect-cas-genes --arrays <dir> --graph <path>"
    " --profiles-dir <dir> --rules-csv <file> [options]\n\n"
    "Required:\n"
    "  --arrays <dir>          MCAAT output folder with CRISPR_Arrays_*.txt\n"
    "  --graph  <path>         Folder or path prefix of the graph from the same run\n"
    "  --profiles-dir <dir>    Folder with HMM profiles (*.hmm), for example\n"
    "                          CasFinder-main/profiles/\n"
    "  --rules-csv <file>      Rules for the Cas types (mcaat/data/cas_rules.csv)\n\n"
    "Optional:\n"
    "  --output-folder <dir>   Folder for the results  [default: <arrays_dir>/cas_detection]\n"
    "  --config <file>         File with key=value lines. Command-line options\n"
    "                          override it\n\n"
    "Keys of the --config file:\n"
    "  profiles-dir=<path>         same as --profiles-dir\n"
    "  rules-csv=<path>            same as --rules-csv\n"
    "  min-normalized-score=0.15   Minimum HMM score in bits per position\n"
    "  beam-width=50               Paths kept while a gene is followed in the graph\n"
    "  intergenic-max=2000         Largest gap between two genes in bp (no effect yet)\n"
    "  intergenic-min=-100         Smallest gap in bp, negative for overlaps (no effect yet)\n"
    "  max-cassette-bp=40000       Largest span of a cassette in bp (no effect yet)\n"
    "  max-genes=10                Largest number of genes per cassette (no effect yet)\n"
    "  sensitivity=false           Use preset values for score, beam width and limits\n\n";

using ConfigSetter = void (*)(DetectCasOptions& config, const std::string& value);

const std::map<std::string, ConfigSetter> kConfigSetters = {
    {"profiles-dir", [](DetectCasOptions& c, const std::string& v) { c.profiles_dir = v; }},
    {"rules-csv", [](DetectCasOptions& c, const std::string& v) { c.rules_csv = v; }},
    {"min-normalized-score",
     [](DetectCasOptions& c, const std::string& v) { c.min_score = std::stod(v); }},
    {"beam-width", [](DetectCasOptions& c, const std::string& v) { c.beam_width = std::stoi(v); }},
    {"intergenic-max",
     [](DetectCasOptions& c, const std::string& v) { c.intergenic_max = std::stoi(v); }},
    {"intergenic-min",
     [](DetectCasOptions& c, const std::string& v) { c.intergenic_min = std::stoi(v); }},
    {"max-cassette-bp",
     [](DetectCasOptions& c, const std::string& v) { c.max_cassette_bp = std::stoi(v); }},
    {"max-genes", [](DetectCasOptions& c, const std::string& v) { c.max_genes = std::stoi(v); }},
    {"sensitivity",
     [](DetectCasOptions& c, const std::string& v) { c.sensitivity = v == "true" || v == "1"; }},
};

void RequireInputs(const DetectCasOptions& command_line) {
    if (command_line.arrays_dir.empty()) {
        throw std::runtime_error("detect-cas-genes: --arrays is required");
    }
    if (command_line.graph_path.empty()) {
        throw std::runtime_error("detect-cas-genes: --graph is required");
    }
}

/// Combines the config file, the command line and the defaults. The command line has priority.
DetectCasOptions BuildConfig(const DetectCasOptions& command_line, const std::string& config_file) {
    DetectCasOptions config;
    if (!config_file.empty()) config = ParseDetectCasConfigFile(config_file);
    config.arrays_dir = command_line.arrays_dir;
    config.graph_path = command_line.graph_path;
    if (!command_line.profiles_dir.empty()) config.profiles_dir = command_line.profiles_dir;
    if (!command_line.rules_csv.empty()) config.rules_csv = command_line.rules_csv;
    config.output_dir = command_line.output_dir.empty()
                            ? (fs::path(command_line.arrays_dir) / "cas_detection").string()
                            : command_line.output_dir;
    return config;
}

bool ContainsHmmProfile(const std::string& folder) {
    return std::any_of(
        fs::directory_iterator(folder), fs::directory_iterator(),
        [](const fs::directory_entry& entry) { return entry.path().extension() == kHmmExtension; });
}

void RequireValidConfig(const DetectCasOptions& config) {
    if (config.profiles_dir.empty()) {
        throw std::runtime_error(
            "detect-cas-genes: --profiles-dir is required.\n"
            "  Pass it on the command line or add  profiles-dir=<path>  to your --config file.");
    }
    if (config.rules_csv.empty()) {
        throw std::runtime_error(
            "detect-cas-genes: --rules-csv is required.\n"
            "  Pass it on the command line or add  rules-csv=<path>  to your --config file.");
    }
    if (!fs::exists(config.profiles_dir)) {
        throw std::runtime_error("profiles-dir does not exist: " + config.profiles_dir);
    }
    if (!fs::is_directory(config.profiles_dir)) {
        throw std::runtime_error("profiles-dir is not a folder: " + config.profiles_dir);
    }
    if (!ContainsHmmProfile(config.profiles_dir)) {
        throw std::runtime_error("profiles-dir contains no .hmm files: " + config.profiles_dir +
                                 "\n  Expected CasFinder HMM profiles (*.hmm) in this folder.");
    }
    if (!fs::exists(config.rules_csv)) {
        throw std::runtime_error("rules-csv does not exist: " + config.rules_csv);
    }
    if (!fs::exists(config.arrays_dir)) {
        throw std::runtime_error("arrays folder does not exist: " + config.arrays_dir);
    }
}

void PrintSummary(const DetectCasOptions& config) {
    std::cout << "\nMCAAT  detect-cas-genes\n\n"
              << "  ▸ Arrays       " << config.arrays_dir << "\n"
              << "  ▸ Graph        " << config.graph_path << "\n"
              << "  ▸ Profiles     " << config.profiles_dir << "\n"
              << "  ▸ Rules        " << config.rules_csv << "\n"
              << "  ▸ Output       " << config.output_dir << "\n\n";
}

std::vector<MappedArray> MapArrays(const DetectCasOptions& config, const SDBG& sdbg,
                                   const Stopwatch& stopwatch) {
    std::cout << "[2/3] Mapping CRISPR arrays to graph...\n";
    std::vector<MappedArray> arrays = ReadMappedArraysFromFolder(config.arrays_dir, sdbg);
    std::cout << "      " << arrays.size() << " arrays mapped"
              << "  (" << stopwatch << " s)\n\n";
    if (arrays.empty()) {
        std::cout << "  No arrays found in " << config.arrays_dir << ".\n\n";
    }
    return arrays;
}

void DetectGenes(const DetectCasOptions& config, const SDBG& sdbg,
                 const std::vector<MappedArray>& arrays, const Stopwatch& stopwatch) {
    std::cout << "[3/3] Detecting Cas genes...\n";
    CasWorkflow workflow(sdbg, config.profiles_dir, config.rules_csv);
    CasWorkflowOptions options;
    options.min_normalized_score = config.min_score;
    options.beam_width = config.beam_width;
    workflow.SetOptions(options);
    if (config.sensitivity) {
        workflow.ApplySensitivityMode(true);
        std::cout << "      sensitivity mode enabled\n";
    }
    const ArrayCassettes cassettes = workflow.DetectAllCassettes(arrays);
    std::cout << "      done  (" << stopwatch << " s)\n\n";
    CasWriter(config.output_dir).Write(cassettes);
}

}  // namespace

DetectCasOptions ParseDetectCasConfigFile(const std::string& path) {
    std::ifstream in(path);
    if (!in) throw std::runtime_error("Cannot open config file: " + path);
    DetectCasOptions config;
    for (const auto& [key, value] : ReadKeyValues(in, {{"#"}, kWhitespace})) {
        const auto setter = kConfigSetters.find(key);
        if (setter != kConfigSetters.end()) setter->second(config, value);
    }
    return config;
}

int RunDetectCasGenes(int argc, char** argv) {
    DetectCasOptions command_line;
    std::string config_file;
    const std::optional<int> exit_code =
        ParseSubcommand(argc, argv, kUsage,
                        {TextOption({"--arrays", "-a"}, command_line.arrays_dir),
                         TextOption({"--graph", "-g"}, command_line.graph_path),
                         TextOption({"--output-folder", "--output"}, command_line.output_dir),
                         TextOption({"--profiles-dir"}, command_line.profiles_dir),
                         TextOption({"--rules-csv"}, command_line.rules_csv),
                         TextOption({"--config", "-c"}, config_file)});
    if (exit_code) return *exit_code;

    RequireInputs(command_line);
    const DetectCasOptions config = BuildConfig(command_line, config_file);
    RequireValidConfig(config);
    fs::create_directories(config.output_dir);
    PrintSummary(config);

    const Stopwatch stopwatch;
    const std::unique_ptr<SDBG> sdbg = LoadPrebuiltGraph(config.graph_path, stopwatch);
    const std::vector<MappedArray> arrays = MapArrays(config, *sdbg, stopwatch);
    if (arrays.empty()) return 0;
    DetectGenes(config, *sdbg, arrays, stopwatch);

    std::cout << "\nOutput: " << config.output_dir << "\n\n";
    return 0;
}

}  // namespace mcaat
