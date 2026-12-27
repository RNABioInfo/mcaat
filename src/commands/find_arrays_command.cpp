#include "commands/find_arrays_command.h"

#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <memory>
#include <omp.h>
#include <stdexcept>
#include <string>

#include "sdbg/sdbg.h"

#include "commands/pipeline.h"
#include "commands/run_artifacts.h"
#include "config/argument_parser.h"
#include "config/settings.h"
#include "config/stopwatch.h"

namespace mcaat {

namespace fs = std::filesystem;

namespace {

void PrintSummary(const Settings& settings) {
    const Settings::CycleFinderSettings& cycle = settings.cycle_finder_settings;
    std::cout << "  ▸ Output      " << settings.output_folder << "\n";
    if (!settings.graph_input.empty()) {
        std::cout << "  ▸ Graph       " << settings.graph_input << "  (pre-built)\n";
    } else {
        std::cout << "  ▸ Input       " << settings.input_files << "\n";
    }
    std::cout << std::fixed << std::setprecision(1) << "  ▸ RAM         " << settings.ram << " GB"
              << "    Threads  " << settings.threads << "\n"
              << "  ▸ Cycles      len " << cycle.cycle_min_length << "–" << cycle.cycle_max_length
              << "   threshold ×" << cycle.threshold_multiplicity << "   low-abundance "
              << (cycle.low_abundance ? "on" : "off") << "\n\n";
}

void RequireValidSettings(const Settings& settings) {
    const std::string invalid = settings.ReportInvalidSettings();
    if (!invalid.empty()) throw std::runtime_error("Invalid settings: " + invalid);
}

std::string JsonString(const std::string& text) {
    std::string quoted = "\"";
    for (const char c : text) {
        if (c == '"' || c == '\\') quoted += '\\';
        quoted += c;
    }
    return quoted + "\"";
}

/// Records the settings of the run in <output_folder>/parameters.json. A failure is not reported,
/// because no later stage reads the file.
void WriteParametersFile(const Settings& settings) {
    const Settings::CycleFinderSettings& cycle = settings.cycle_finder_settings;
    const Settings::DnaSequenceSettings& dna = settings.dna_sequence_settings;
    std::ofstream out(fs::path(settings.output_folder) / "parameters.json");
    out << std::boolalpha << "{\n"
        << "  \"input_files\": " << JsonString(settings.input_files) << ",\n"
        << "  \"graph_input\": " << JsonString(settings.graph_input) << ",\n"
        << "  \"output_folder\": " << JsonString(settings.output_folder) << ",\n"
        << "  \"graph_folder\": " << JsonString(settings.graph_folder) << ",\n"
        << "  \"cycles_folder\": " << JsonString(settings.cycles_folder) << ",\n"
        << "  \"benchmark_file\": " << JsonString(settings.benchmark_file) << ",\n"
        << "  \"output_file\": " << JsonString(settings.output_file) << ",\n"
        << "  \"ram_gb\": " << std::fixed << std::setprecision(2) << settings.ram << ",\n"
        << "  \"threads\": " << settings.threads << ",\n"
        << "  \"autoclean\": " << settings.autoclean << ",\n"
        << "  \"cycle_finder\": {\n"
        << "    \"threshold_multiplicity\": " << cycle.threshold_multiplicity << ",\n"
        << "    \"cycle_min_length\": " << cycle.cycle_min_length << ",\n"
        << "    \"cycle_max_length\": " << cycle.cycle_max_length << ",\n"
        << "    \"low_abundance\": " << cycle.low_abundance << "\n"
        << "  },\n"
        << "  \"dna_sequence\": {\n"
        << "    \"spacer_min_length\": " << dna.spacer_min_length << ",\n"
        << "    \"spacer_max_length\": " << dna.spacer_max_length << ",\n"
        << "    \"repeat_min_length\": " << dna.repeat_min_length << ",\n"
        << "    \"repeat_max_length\": " << dna.repeat_max_length << "\n"
        << "  }\n"
        << "}\n";
}

void RunTimedStage(const std::string& title, const std::function<void()>& stage) {
    const Stopwatch stopwatch;
    std::cout << title << "\n";
    stage();
    std::cout << "      done in " << stopwatch << " s\n\n";
}

std::unique_ptr<SDBG> ObtainGraph(const Settings& settings) {
    std::unique_ptr<SDBG> sdbg;
    const bool build = settings.graph_input.empty();
    RunTimedStage(build ? "[1/4] Building de Bruijn graph..." : "[1/4] Using pre-built graph", [&] {
        if (build) BuildGraph(settings);
        sdbg = LoadGraph(settings);
    });
    return sdbg;
}

void CleanUp(const Settings& settings, RunArtifacts& artifacts) {
    std::cout << "[4/4] Cleaning up...\n";
    if (settings.autoclean) {
        RemoveIntermediateFiles(artifacts);
    } else {
        std::cout << "  ▸ Intermediate files kept (autoclean=false)\n";
    }
}

}  // namespace

int RunFindArrays(int argc, char** argv) {
    std::cout << "\nMCAAT — Metagenomic CRISPR Array Analysis\n\n";
    const ParsedArguments arguments = ParseArguments(argc, argv);
    if (arguments.show_help) {
        std::cout << HelpText();
        return 0;
    }
    const Settings& settings = arguments.settings;
    PrintSummary(settings);

    // Nothing is written before the settings are known to be valid.
    RequireValidSettings(settings);

    // Sections without an explicit thread count, including MEGAHIT's, follow --threads too.
    omp_set_num_threads(static_cast<int>(settings.threads));

    RunArtifacts artifacts = PrepareOutput(settings);
    const Stopwatch stopwatch;
    WriteParametersFile(settings);

    const std::unique_ptr<SDBG> sdbg = ObtainGraph(settings);
    RunTimedStage("[2/4] Finding CRISPR cycles...", [&] { FindCycles(settings, *sdbg); });
    RunTimedStage("[3/4] Post-processing arrays...", [&] { BuildArrays(settings); });
    CleanUp(settings, artifacts);

    std::cout << "\nDone in " << stopwatch << " s\n"
              << "Output: " << settings.output_folder << "\n\n";
    return 0;
}

}  // namespace mcaat
