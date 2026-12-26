#include "mcaat/cli/find_arrays_command.h"

#include <chrono>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

#include "mcaat/cli/argument_parser.h"
#include "mcaat/pipeline/pipeline.h"
#include "sdbg/sdbg.h"

namespace {

bool check_for_error(Settings& settings) {
    string erroneous_message = settings.print_settings();
    if (erroneous_message.empty()) return false;
    cout << "  Errors found in: " << erroneous_message << "\n";
    return true;
}

}  // namespace

void write_parameters_file(const Settings& settings) {
    auto jstr = [](const std::string& s) -> std::string {
        std::string out = "\"";
        for (char c : s) {
            if (c == '"')  out += "\\\"";
            else if (c == '\\') out += "\\\\";
            else out += c;
        }
        return out + "\"";
    };
    std::ofstream pj((fs::path(settings.output_folder) / "parameters.json").string());
    pj << "{\n"
       << "  \"input_files\": "         << jstr(settings.input_files)   << ",\n"
       << "  \"graph_input\": "         << jstr(settings.graph_input)   << ",\n"
       << "  \"output_folder\": "       << jstr(settings.output_folder) << ",\n"
       << "  \"graph_folder\": "        << jstr(settings.graph_folder)  << ",\n"
       << "  \"cycles_folder\": "       << jstr(settings.cycles_folder) << ",\n"
       << "  \"output_file\": "         << jstr(settings.output_file)   << ",\n"
       << "  \"ram_gb\": "              << std::fixed << std::setprecision(2) << settings.ram << ",\n"
       << "  \"threads\": "             << settings.threads << ",\n"
       << "  \"autoclean\": "           << (settings.autoclean ? "true" : "false") << ",\n"
       << "  \"cycle_finder\": {\n"
       << "    \"threshold_multiplicity\": " << settings.cycle_finder_settings.threshold_multiplicity << ",\n"
       << "    \"cycle_min_length\": "       << settings.cycle_finder_settings.cycle_min_length << ",\n"
       << "    \"cycle_max_length\": "       << settings.cycle_finder_settings.cycle_max_length << ",\n"
       << "    \"low_abundance\": "          << (settings.cycle_finder_settings.low_abundance ? "true" : "false") << "\n"
       << "  },\n"
       << "  \"dna_sequence\": {\n"
       << "    \"spacer_min_length\": " << settings.dna_sequence_settings.spacer_min_length << ",\n"
       << "    \"spacer_max_length\": " << settings.dna_sequence_settings.spacer_max_length << ",\n"
       << "    \"repeat_min_length\": " << settings.dna_sequence_settings.repeat_min_length << ",\n"
       << "    \"repeat_max_length\": " << settings.dna_sequence_settings.repeat_max_length << "\n"
       << "  }\n"
       << "}\n";
}

int run_find_arrays(int argc, char** argv) {
    cout << "\nMCAAT — Metagenomic CRISPR Array Analysis\n\n";

    Settings settings = parse_arguments(argc, argv);
    if (check_for_error(settings)) {
        cout << "  Folder " << settings.output_folder << " will be deleted.\n";
        cout << "  Remove it? (y/n): ";
        char answer;
        cin >> answer;
        if (answer != 'y' && answer != 'Y') {
            cout << "  Exiting.\n";
            return 1;
        }
        fs::remove_all(settings.output_folder);
        return 1;
    }

    auto t_start = chrono::high_resolution_clock::now();
    auto step_elapsed = [](chrono::high_resolution_clock::time_point t0) {
        return chrono::duration<double>(chrono::high_resolution_clock::now() - t0).count();
    };

    write_parameters_file(settings);

    SDBG sdbg;
    auto t0 = chrono::high_resolution_clock::now();
    if (settings.graph_input.empty()) {
        cout << "[1/4] Building de Bruijn graph...\n";
        step_build_graph(settings);
    } else {
        cout << "[1/4] Using pre-built graph\n";
    }
    step_load_graph(settings, sdbg);
    cout << "      done in " << fixed << setprecision(1) << step_elapsed(t0) << " s\n\n";

    t0 = chrono::high_resolution_clock::now();
    cout << "[2/4] Finding CRISPR cycles...\n";
    step_find_cycles(settings);
    cout << "      done in " << fixed << setprecision(1) << step_elapsed(t0) << " s\n\n";

    t0 = chrono::high_resolution_clock::now();
    cout << "[3/4] Post-processing arrays...\n";
    step_post_process(settings);
    cout << "      done in " << fixed << setprecision(1) << step_elapsed(t0) << " s\n\n";

    cout << "[4/4] Cleaning up...\n";
    if (settings.autoclean) {
        step_cleanup(settings);
    } else {
        cout << "  ▸ Intermediate files kept (autoclean=false)\n";
    }

    double total = step_elapsed(t_start);
    cout << "\nDone in " << fixed << setprecision(1) << total << " s\n"
         << "Output: " << settings.output_folder << "\n\n";

    return 0;
}
