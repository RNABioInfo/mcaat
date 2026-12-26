#include "mcaat/config/settings.h"

#include <algorithm>
#include <cctype>
#include <chrono>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <thread>

#include "mcaat/config/system_info.h"
#include "mcaat/config/value_parser.h"

string Settings::get_timestamp() {
    auto now = chrono::system_clock::now();
    auto in_time_t = chrono::system_clock::to_time_t(now);
    stringstream ss;
    ss << put_time(localtime(&in_time_t), "%Y-%m-%d_%H-%M-%S");
    return ss.str();
}

size_t Settings::max_threads() const {
    return thread::hardware_concurrency();
}

map<string, pair<bool, string>> Settings::validate_settings() const {
    map<string, pair<bool, string>> settings_message_map;
    auto report = [&](const string& name, bool valid, const string& value, const string& problem) {
        settings_message_map[name] = make_pair(valid, valid ? value : problem);
    };

    if (graph_input.empty()) {
        istringstream iss(input_files);
        string token, missing;
        size_t file_count = 0;
        for (; iss >> token; ++file_count)
            if (!fs::exists(token)) missing += " " + token;
        report("Input Files", file_count >= 1 && file_count <= 2 && missing.empty(), input_files,
               missing.empty() ? "One or two input files are required, got " + to_string(file_count)
                               : "File(s) not found:" + missing);
    } else {
        const string prefix = graph_prefix();
        report("Input Graph", fs::exists(prefix + ".sdbg_info"), graph_input,
               "No SDBG graph found at " + graph_input + " (expected file " + prefix + ".sdbg_info)");
    }

    ostringstream ram_text;
    ram_text << fixed << setprecision(2) << ram << " GB";
    const double total_ram = get_total_system_ram();
    const bool ram_fits = total_ram <= 0.0 || ram <= total_ram;
    report("RAM", ram >= 1.0 && ram_fits, ram_text.str(),
           "Value " + ram_text.str() + " is invalid (" +
               (ram_fits ? "must be at least 1 GB" : "exceeds the system memory") + ")");

    // hardware_concurrency() may return 0 when the number is unknown.
    const size_t max_t = max_threads();
    report("Threads", threads > 0 && (max_t == 0 || threads <= max_t), to_string(threads) + " thread(s)",
           "Value " + to_string(threads) + " is invalid (must be between 1 and " + to_string(max_t) + ")");

    report("Output Folder", !output_folder.empty(), output_folder, "Invalid output folder");

    auto report_range = [&](const string& name, int low, int high) {
        const string range = to_string(low) + "-" + to_string(high);
        report(name, low <= high, range, "Minimum is greater than maximum: " + range);
    };
    report_range("Cycle Length", cycle_finder_settings.cycle_min_length, cycle_finder_settings.cycle_max_length);
    report_range("Spacer Length", dna_sequence_settings.spacer_min_length, dna_sequence_settings.spacer_max_length);
    report_range("Repeat Length", dna_sequence_settings.repeat_min_length, dna_sequence_settings.repeat_max_length);

    return settings_message_map;
}

string Settings::graph_prefix() const {
    if (graph_input.empty()) return graph_folder + "/graph";
    return fs::is_directory(graph_input) ? graph_input + "/graph" : graph_input;
}

string Settings::print_settings() {
    string erroneous_properties;
    auto settings_map = validate_settings();
    for (const auto& [key, value] : settings_map) {
        if (!value.first) {
            erroneous_properties += (erroneous_properties.empty() ? "" : ", ") + key;
            cerr << "  [✗] " << key << ": " << value.second << "\n";
        }
    }
    return erroneous_properties;
}

bool Settings::LoadFromFile(const std::string& path) {
    std::ifstream file(path);
    if (!file.is_open()) {
        std::cerr << "Could not open settings file: " << path << std::endl;
        return false;
    }
    std::string line;
    auto trim = [](std::string s) {
        // trim in place
        const char* ws = " \t\n\r\f\v";
        s.erase(0, s.find_first_not_of(ws));
        s.erase(s.find_last_not_of(ws) + 1);
        return s;
    };
    while (std::getline(file, line)) {
        // Remove comments
        size_t posc = line.find('#');
        if (posc != std::string::npos) line = line.substr(0, posc);
        size_t pos2 = line.find("//");
        if (pos2 != std::string::npos) line = line.substr(0, pos2);
        string s = trim(line);
        if (s.empty()) continue;
        size_t eq = s.find('=');
        if (eq == std::string::npos) continue;
        string key = trim(s.substr(0, eq));
        string val = trim(s.substr(eq + 1));

        // Normalize key: replace underscores with dashes so both formats are accepted
        std::replace(key.begin(), key.end(), '_', '-');

        // Interpret known keys
        if (key == "input-files") {
            // allow space/comma/semicolon-separated file list; normalize to single-space separated
            vector<string> tokens;
            string cur;
            for (char c : val) {
                if (c == ',' || c == ';') c = ' ';
                if (!isspace(static_cast<unsigned char>(c))) {
                    cur.push_back(c);
                } else {
                    if (!cur.empty()) {
                        tokens.push_back(cur);
                        cur.clear();
                    }
                }
            }
            if (!cur.empty()) tokens.push_back(cur);
            // join with single space so older code (SDBGBuild) gets consistent formatting
            this->input_files.clear();
            for (size_t i = 0; i < tokens.size(); ++i) {
                this->input_files += tokens[i];
                if (i + 1 < tokens.size()) this->input_files += " ";
            }
        } else if (key == "graph") {
            this->graph_input = val;
        } else if (key == "ram") {
            this->ram = value_parser::parse_memory_gb(key, val);
        } else if (key == "threads" || key == "thread") {
            this->threads = value_parser::parse_count(key, val, 1);
        } else if (key == "output-folder") { this->output_folder = val; }
        else if (key == "graph-folder") { this->graph_folder = val; }
        else if (key == "cycles-folder") { this->cycles_folder = val; }
        else if (key == "output-file") { this->output_file = val; }
        else if (key == "cycle-max-length") { this->cycle_finder_settings.cycle_max_length = value_parser::parse_length(key, val); }
        else if (key == "cycle-min-length") { this->cycle_finder_settings.cycle_min_length = value_parser::parse_length(key, val); }
        else if (key == "threshold-multiplicity") { this->cycle_finder_settings.threshold_multiplicity = value_parser::parse_count(key, val); }
        else if (key == "low-abundance") {
            this->cycle_finder_settings.low_abundance = value_parser::parse_bool(key, val);
        }
        else if (key == "autoclean") {
            this->autoclean = value_parser::parse_bool(key, val);
        }
        else if (key == "spacer-min-length") { this->dna_sequence_settings.spacer_min_length = value_parser::parse_length(key, val); }
        else if (key == "spacer-max-length") { this->dna_sequence_settings.spacer_max_length = value_parser::parse_length(key, val); }
        else if (key == "repeat-min-length") { this->dna_sequence_settings.repeat_min_length = value_parser::parse_length(key, val); }
        else if (key == "repeat-max-length") { this->dna_sequence_settings.repeat_max_length = value_parser::parse_length(key, val); }
        else {
            // Not an error, so that files written for a newer version still load.
            std::cerr << "Warning: unknown key '" << key << "' in settings file " << path << std::endl;
        }
    }
    file.close();
    return true;
}
