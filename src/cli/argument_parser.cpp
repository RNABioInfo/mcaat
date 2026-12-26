#include "mcaat/cli/argument_parser.h"

#include <algorithm>
#include <cctype>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "mcaat/config/system_info.h"

Settings parse_arguments(int argc, char* argv[]) {
    vector<string> input_files_default;
    Settings settings;

    // Get timestamp for fallback folder naming
    string timestamp = settings.get_timestamp();

    // Pre-scan for --settings so file values can be used as defaults and CLI overrides them
    for (int j = 1; j < argc; ++j) {
        if (string(argv[j]) == "--settings" && j + 1 < argc) {
            string settings_file = argv[j + 1];
            if (!settings.LoadFromFile(settings_file))
                throw runtime_error("Error: could not load settings from " + settings_file);
            break;
        }
    }

     bool output_folder_provided = false;
 bool required_files_provided = false;
     bool input_files_from_settings = false;
    for (int i = 1; i < argc; ++i) {
        string arg = argv[i];

        if (arg == "--help" || arg == "-h") {
            cout << "\nMCAAT — Metagenomic CRISPR Array Analysis\n\n"
                 << "Usage:\n"
                 << "  mcaat --input-files <file1> [file2] [options]\n"
                 << "  mcaat --graph <path> [options]\n"
                 << "\nInput (one required):\n"
                 << "  --input-files <file1> [file2]   One or two FASTA/FASTQ files (plain or gzipped)\n"
                 << "  --graph <path>                  Pre-built SDBG graph folder (skips construction)\n"
                 << "\nOptions:\n"
                 << "  --output-folder <path>          Output directory  [default: mcaat_run_TIMESTAMP]\n"
                 << "  --ram <amount>                  Memory cap: B/K/M/G suffix  [default: 95% system]\n"
                 << "  --threads <num>                 Thread count  [default: CPU cores - 2]\n"
                 << "  --cycle-max-length <int>        Maximum cycle length  [default: 77]\n"
                 << "  --cycle-min-length <int>        Minimum cycle length  [default: 27]\n"
                 << "  --threshold-multiplicity <int>  Edge multiplicity cutoff  [default: 20]\n"
                 << "  --low-abundance <true|false>    Low-abundance mode  [default: true]\n"
                 << "  --autoclean <true|false>         Remove intermediate files after run  [default: true]\n"
                 << "  --min-spacer-len <int>           Minimum spacer length  [default: 23]\n"
                 << "  --max-spacer-len <int>           Maximum spacer length  [default: 50]\n"
                 << "  --min-repeat-len <int>           Minimum repeat length  [default: 23]\n"
                 << "  --max-repeat-len <int>           Maximum repeat length  [default: 55]\n"
                 << "  --benchmark <file>              Expected sequences for evaluation\n"
                 << "  --settings <path>               Key=value settings file (CLI overrides)\n"
                 << "  --help, -h                      Show this message\n\n";
            exit(0);
        }
       
        if (arg == "--input-files" || arg == "--input_files" || arg == "-i") {
            while (++i < argc && argv[i][0] != '-') {
                input_files_default.push_back(argv[i]);
                
            }
            --i;
            required_files_provided = true;
        } else if (arg == "--graph") {
            if (++i < argc) {
                settings.graph_input = argv[i];
                // Accept a directory (auto-appends /graph in step_load_graph)
                // or a file prefix — validate by checking the .sdbg_info file exists
                std::string prefix = fs::is_directory(settings.graph_input)
                    ? settings.graph_input + "/graph"
                    : settings.graph_input;
                if (!fs::exists(prefix + ".sdbg_info")) {
                    throw runtime_error("Error: No SDBG graph found at: " + settings.graph_input +
                        "\n  Expected file: " + prefix + ".sdbg_info");
                }
                required_files_provided = true;
            } else {
                throw runtime_error("Error: Missing value for --graph");
            }
        } else if (arg == "--benchmark") {
            if (++i < argc) {
                settings.benchmark_file = argv[i];
            } else {
                throw runtime_error("Error: Missing value for --benchmark");
            }
        } else if (arg == "--ram") {
            if (++i < argc) {
                string ram_input = argv[i];
                try {
                    double value = 0.0;
                    char unit = 'G';
                    size_t pos = ram_input.find_first_not_of("0123456789.");
                    if (pos != string::npos) {
                        value = stod(ram_input.substr(0, pos));
                        unit = toupper(ram_input[pos]);
                    } else {
                        value = stod(ram_input);
                    }

                    switch (unit) {
                        case 'B': settings.ram = value / (1024.0 * 1024.0 * 1024.0); break;
                        case 'K': settings.ram = value / (1024.0 * 1024.0); break;
                        case 'M': settings.ram = value / 1024.0; break;
                        case 'G': settings.ram = value; break;
                        default:
                            throw runtime_error("Error: Invalid RAM unit. Use B, K, M, or G.");
                    }

                    double total_ram = get_total_system_ram();
                    if (settings.ram < 1.0) {
                        throw runtime_error("Error: RAM value " + to_string(settings.ram) +
                                            " GB is too low (must be at least 1 GB)");
                    }
                    if (settings.ram > total_ram) {
                        throw runtime_error("Error: RAM value " + to_string(settings.ram) +
                                            " GB exceeds system total of " + to_string(total_ram) + " GB");
                    }
                } catch (const invalid_argument&) {
                    throw runtime_error("Error: Invalid RAM value provided: " + ram_input);
                }
            } else {
                throw runtime_error("Error: Missing value for --ram");
            }
        } else if (arg == "--threads") {
            if (++i < argc) {
                try {
                    settings.threads = stoul(argv[i]);
                } catch (...) {
                    throw runtime_error("Error: Invalid value for --threads: " + string(argv[i]));
                }
            } else {
                throw runtime_error("Error: Missing value for --threads");
            }
        } else if (arg == "--output-folder" || arg == "--output_folder") {
            if (++i < argc) {
                settings.output_folder = string(argv[i]);
                output_folder_provided = true;
            } else {
                throw runtime_error("Error: Missing value for --output-folder");
            }
        }
        else if (arg == "--cycle-max-length") {
            if (++i < argc) {
                try {
                    settings.cycle_finder_settings.cycle_max_length = stoi(argv[i]);
                } catch (...) {
                    throw runtime_error("Error: Invalid value for --cycle-max-length: " + string(argv[i]));
                }
            } else {
                throw runtime_error("Error: Missing value for --cycle-max-length");
            }
        } else if (arg == "--cycle-min-length") {
            if (++i < argc) {
                try {
                    settings.cycle_finder_settings.cycle_min_length = stoi(argv[i]);
                } catch (...) {
                    throw runtime_error("Error: Invalid value for --cycle-min-length: " + string(argv[i]));
                }
            } else {
                throw runtime_error("Error: Missing value for --cycle-min-length");
            }
        } else if (arg == "--threshold-multiplicity") {
            if (++i < argc) {
                try {
                    settings.cycle_finder_settings.threshold_multiplicity = stoull(argv[i]);
                } catch (...) {
                    throw runtime_error("Error: Invalid value for --threshold-multiplicity: " + string(argv[i]));
                }
            } else {
                throw runtime_error("Error: Missing value for --threshold-multiplicity");
            }
        } else if (arg == "--low-abundance") {
            if (++i < argc) {
                string value = argv[i];
                std::transform(value.begin(), value.end(), value.begin(), ::tolower);
                settings.cycle_finder_settings.low_abundance = (value == "1" || value == "true" || value == "yes");
            } else {
                throw runtime_error("Error: Missing value for --low-abundance");
            }
        } else if (arg == "--autoclean") {
            if (++i < argc) {
                string value = argv[i];
                std::transform(value.begin(), value.end(), value.begin(), ::tolower);
                settings.autoclean = (value == "1" || value == "true" || value == "yes");
            } else {
                throw runtime_error("Error: Missing value for --autoclean");
            }
        } else if (arg == "--min-spacer-len") {
            if (++i < argc) {
                try { settings.dna_sequence_settings.spacer_min_length = stoi(argv[i]); }
                catch (...) { throw runtime_error("Error: Invalid value for --min-spacer-len: " + string(argv[i])); }
            } else { throw runtime_error("Error: Missing value for --min-spacer-len"); }
        } else if (arg == "--max-spacer-len") {
            if (++i < argc) {
                try { settings.dna_sequence_settings.spacer_max_length = stoi(argv[i]); }
                catch (...) { throw runtime_error("Error: Invalid value for --max-spacer-len: " + string(argv[i])); }
            } else { throw runtime_error("Error: Missing value for --max-spacer-len"); }
        } else if (arg == "--min-repeat-len") {
            if (++i < argc) {
                try { settings.dna_sequence_settings.repeat_min_length = stoi(argv[i]); }
                catch (...) { throw runtime_error("Error: Invalid value for --min-repeat-len: " + string(argv[i])); }
            } else { throw runtime_error("Error: Missing value for --min-repeat-len"); }
        } else if (arg == "--max-repeat-len") {
            if (++i < argc) {
                try { settings.dna_sequence_settings.repeat_max_length = stoi(argv[i]); }
                catch (...) { throw runtime_error("Error: Invalid value for --max-repeat-len: " + string(argv[i])); }
            } else { throw runtime_error("Error: Missing value for --max-repeat-len"); }
        }
    }
    // If settings file provided input_files, allow it as equivalent to CLI --input-files
    if (input_files_default.empty() && !settings.input_files.empty()) {
        std::istringstream iss(settings.input_files);
        string token;
        while (iss >> token) {
            input_files_default.push_back(token);
        }
        required_files_provided = true;
        input_files_from_settings = true;
    }

    if (!required_files_provided && input_files_default.empty() && settings.input_files.empty() && settings.graph_input.empty()) {
        throw runtime_error("Error: No input provided. Use --input-files <file1> [file2] or --graph <path>");
    }
    // Set default output folder if not provided (only if not set by settings file)
    if (!output_folder_provided && settings.output_folder.empty()) {
        settings.output_folder = "mcaat_run_" + timestamp;
    }

    // Set subfolders and output file (but allow them to be set in settings file)
    if (settings.graph_folder.empty())
        settings.graph_folder = (fs::path(settings.output_folder) / "graph").string();
    if (settings.cycles_folder.empty())
        settings.cycles_folder = (fs::path(settings.output_folder) / "cycles").string();
    if (settings.output_file.empty())
        settings.output_file = (fs::path(settings.output_folder) / "CRISPR_Arrays.txt").string();

    // Apply defaults before printing
    if (settings.threads == 0) {
        size_t hc = thread::hardware_concurrency();
        settings.threads = (hc > 2) ? hc - 2 : 1;
    }
    if (settings.ram == 0.0) {
        settings.ram = get_total_system_ram() * 0.95;
        if (settings.ram < 1.0) {
            cerr << "Warning: could not read system RAM, defaulting to 4G" << endl;
            settings.ram = 4.0;
        }
    }

    // Print settings summary
    cout << "  ▸ Output      " << settings.output_folder << "\n";
    if (!settings.graph_input.empty())
        cout << "  ▸ Graph       " << settings.graph_input << "  (pre-built)\n";
    else
        cout << "  ▸ Input       " << settings.input_files << "\n";
    cout << fixed << setprecision(1)
         << "  ▸ RAM         " << settings.ram << " GB"
         << "    Threads  " << settings.threads << "\n"
         << "  ▸ Cycles      len " << settings.cycle_finder_settings.cycle_min_length
         << "–" << settings.cycle_finder_settings.cycle_max_length
         << "   threshold ×" << settings.cycle_finder_settings.threshold_multiplicity
         << "   low-abundance " << (settings.cycle_finder_settings.low_abundance ? "on" : "off") << "\n\n";

    // Validate input files before creating any directories (skipped when --graph is used)
    if (settings.graph_input.empty()) {
        if (input_files_default.size() < 1 || input_files_default.size() > 2) {
            throw runtime_error("Error: You must provide one or two input files.");
        }

        static const set<string> valid_exts = {".fa", ".fasta", ".fq", ".fastq", ".gz"};
        for (const auto& file : input_files_default) {
            if (!fs::exists(file)) {
                throw runtime_error("Error: Input file " + file + " does not exist.");
            }
            fs::path p(file);
            if (valid_exts.find(p.extension().string()) == valid_exts.end()) {
                cerr << "Warning: " << file << " has an unexpected extension, expected FASTA/FASTQ (.fa/.fasta/.fq/.fastq/.gz)" << endl;
            }
            if (required_files_provided && !input_files_from_settings) {
                if (!settings.input_files.empty()) settings.input_files += " ";
                settings.input_files += file;
            }
        }
    } else {
        // graph_input already shown in settings summary above
    }

    // Create directories (after input validation)
    try {
        fs::create_directories(settings.output_folder);
        fs::create_directories(settings.graph_folder);
        fs::create_directories(settings.cycles_folder);
    } catch (const fs::filesystem_error& e) {
        throw runtime_error("Error: Could not create directories: " + string(e.what()));
    }

    return settings;
}
