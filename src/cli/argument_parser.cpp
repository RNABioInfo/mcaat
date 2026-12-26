#include "mcaat/cli/argument_parser.h"

#include <algorithm>
#include <functional>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>
#include <vector>

#include "mcaat/config/system_info.h"
#include "mcaat/config/value_parser.h"

namespace {

using value_parser::parse_bool;
using value_parser::parse_count;
using value_parser::parse_length;
using value_parser::parse_memory_gb;

struct Option {
    std::vector<std::string> names;  // the first one is shown in the help
    std::string value_name;
    std::string description;
    std::function<void(Settings&, const std::string& name, const std::string& value)> apply;
};

std::string on_off(bool value) { return value ? "true" : "false"; }

/// All options that take exactly one value.
const std::vector<Option>& value_options() {
    static const std::vector<Option> options = [] {
        const Settings defaults;
        const auto& cycle = defaults.cycle_finder_settings;
        const auto& dna = defaults.dna_sequence_settings;
        auto shown = [](const std::string& text, const auto& value) {
            std::ostringstream out;
            out << text << "  [default: " << value << "]";
            return out.str();
        };
        using S = Settings;
        using Str = const std::string&;
        return std::vector<Option>{
            {{"--graph"}, "<path>", "Pre-built SDBG graph folder (skips construction)",
             [](S& s, Str, Str v) { s.graph_input = v; }},
            {{"--output-folder", "--output_folder"}, "<path>", shown("Output directory", "mcaat_run_TIMESTAMP"),
             [](S& s, Str, Str v) { s.output_folder = v; }},
            {{"--ram"}, "<amount>", shown("Memory limit, at least 1G: B/K/M/G suffix", "95% system"),
             [](S& s, Str n, Str v) { s.ram = parse_memory_gb(n, v); }},
            {{"--threads", "--thread"}, "<num>", shown("Thread count; changes speed, not results", "CPU threads - 2"),
             [](S& s, Str n, Str v) { s.threads = parse_count(n, v, 1); }},
            {{"--cycle-max-length"}, "<int>", shown("Maximum cycle length", cycle.cycle_max_length),
             [](S& s, Str n, Str v) { s.cycle_finder_settings.cycle_max_length = parse_length(n, v); }},
            {{"--cycle-min-length"}, "<int>", shown("Minimum cycle length", cycle.cycle_min_length),
             [](S& s, Str n, Str v) { s.cycle_finder_settings.cycle_min_length = parse_length(n, v); }},
            {{"--threshold-multiplicity"}, "<int>", shown("Edge multiplicity cutoff", cycle.threshold_multiplicity),
             [](S& s, Str n, Str v) { s.cycle_finder_settings.threshold_multiplicity = parse_count(n, v); }},
            {{"--low-abundance"}, "<true|false>", shown("Keep edges seen only once", on_off(cycle.low_abundance)),
             [](S& s, Str n, Str v) { s.cycle_finder_settings.low_abundance = parse_bool(n, v); }},
            {{"--autoclean"}, "<true|false>", shown("Remove intermediate files after run", on_off(defaults.autoclean)),
             [](S& s, Str n, Str v) { s.autoclean = parse_bool(n, v); }},
            {{"--min-spacer-len"}, "<int>", shown("Minimum spacer length", dna.spacer_min_length),
             [](S& s, Str n, Str v) { s.dna_sequence_settings.spacer_min_length = parse_length(n, v); }},
            {{"--max-spacer-len"}, "<int>", shown("Maximum spacer length", dna.spacer_max_length),
             [](S& s, Str n, Str v) { s.dna_sequence_settings.spacer_max_length = parse_length(n, v); }},
            {{"--min-repeat-len"}, "<int>", shown("Minimum repeat length", dna.repeat_min_length),
             [](S& s, Str n, Str v) { s.dna_sequence_settings.repeat_min_length = parse_length(n, v); }},
            {{"--max-repeat-len"}, "<int>", shown("Maximum repeat length", dna.repeat_max_length),
             [](S& s, Str n, Str v) { s.dna_sequence_settings.repeat_max_length = parse_length(n, v); }},
            {{"--benchmark"}, "<file>", "Expected sequences (stored, not used yet)",
             [](S& s, Str, Str v) { s.benchmark_file = v; }},
            // Loaded before all other options, see parse_arguments().
            {{"--settings"}, "<path>", "Key=value settings file (CLI overrides)", [](S&, Str, Str) {}},
        };
    }();
    return options;
}

bool is_input_option(const std::string& argument) {
    return argument == "--input-files" || argument == "--input_files" || argument == "-i";
}

bool is_help_option(const std::string& argument) { return argument == "--help" || argument == "-h"; }

const Option* find_option(const std::string& name) {
    for (const auto& option : value_options())
        if (std::find(option.names.begin(), option.names.end(), name) != option.names.end()) return &option;
    return nullptr;
}

size_t edit_distance(const std::string& a, const std::string& b) {
    std::vector<size_t> row(b.size() + 1);
    std::iota(row.begin(), row.end(), size_t{0});
    for (size_t i = 1; i <= a.size(); ++i) {
        size_t diagonal = row[0];
        row[0] = i;
        for (size_t j = 1; j <= b.size(); ++j) {
            const size_t substitution = diagonal + (a[i - 1] == b[j - 1] ? 0 : 1);
            diagonal = row[j];
            row[j] = std::min({row[j] + 1, row[j - 1] + 1, substitution});
        }
    }
    return row[b.size()];
}

[[noreturn]] void reject_unknown(const std::string& argument) {
    std::vector<std::string> names = {"--input-files", "--help"};
    for (const auto& option : value_options()) names.push_back(option.names.front());
    const auto closest = std::min_element(names.begin(), names.end(), [&](const auto& a, const auto& b) {
        return edit_distance(argument, a) < edit_distance(argument, b);
    });
    std::string message = "Unknown argument: " + argument;
    if (edit_distance(argument, *closest) <= 3) message += " (did you mean " + *closest + "?)";
    throw std::runtime_error(message + ". See mcaat --help");
}

/// Value that follows argv[i]. Moves i to the value.
std::string next_value(int argc, const char* const argv[], int& i) {
    const std::string name = argv[i];
    if (i + 1 >= argc || std::string(argv[i + 1]).rfind("--", 0) == 0)
        throw std::runtime_error("Missing value for " + name);
    return argv[++i];
}

void apply_defaults(Settings& settings) {
    if (settings.output_folder.empty()) settings.output_folder = "mcaat_run_" + settings.get_timestamp();
    const fs::path output(settings.output_folder);
    if (settings.graph_folder.empty()) settings.graph_folder = (output / "graph").string();
    if (settings.cycles_folder.empty()) settings.cycles_folder = (output / "cycles").string();
    if (settings.output_file.empty()) settings.output_file = (output / "CRISPR_Arrays.txt").string();

    if (settings.threads == 0) {
        const size_t available = settings.max_threads();
        settings.threads = available > 2 ? available - 2 : 1;
    }
    if (settings.ram == 0.0) {
        settings.ram = get_total_system_ram() * 0.95;
        if (settings.ram < 1.0) {
            std::cerr << "Warning: could not read system RAM, defaulting to 4G" << std::endl;
            settings.ram = 4.0;
        }
    }
}

void warn_unusual_extensions(const std::vector<std::string>& files) {
    static const std::set<std::string> known = {".fa", ".fasta", ".fq", ".fastq", ".gz"};
    for (const auto& file : files)
        if (known.count(fs::path(file).extension().string()) == 0)
            std::cerr << "Warning: " << file
                      << " has an unexpected extension, expected FASTA/FASTQ (.fa/.fasta/.fq/.fastq/.gz)\n";
}

std::string help_line(const std::string& usage, const std::string& description) {
    std::ostringstream out;
    out << "  " << std::left << std::setw(33) << usage << " " << description << "\n";
    return out.str();
}

}  // namespace

std::string help_text() {
    std::string text =
        "Usage:\n"
        "  mcaat --input-files <file1> [file2] [options]\n"
        "  mcaat --graph <path> [options]\n"
        "  mcaat detect-cas-genes --help\n"
        "  mcaat phage-curate --help\n"
        "\nInput (one required):\n" +
        help_line("--input-files <file1> [file2]", "One or two FASTA/FASTQ files (plain or gzipped)");
    for (const auto& option : value_options()) {
        text += help_line(option.names.front() + " " + option.value_name, option.description);
        if (option.names.front() == "--graph") text += "\nOptions:\n";
    }
    return text + help_line("--help, -h", "Show this message") + "\n";
}

ParsedArguments parse_arguments(int argc, const char* const argv[]) {
    ParsedArguments result;
    Settings& settings = result.settings;

    // The settings file comes first, so that every command-line option can override it.
    for (int i = 1; i < argc; ++i) {
        if (is_help_option(argv[i])) {
            result.show_help = true;
            return result;
        }
        if (std::string(argv[i]) == "--settings") {
            const std::string path = next_value(argc, argv, i);
            if (!settings.LoadFromFile(path)) throw std::runtime_error("Could not load settings from " + path);
        }
    }

    std::vector<std::string> input_files;
    for (int i = 1; i < argc; ++i) {
        const std::string argument = argv[i];
        if (is_input_option(argument)) {
            const size_t before = input_files.size();
            while (i + 1 < argc && argv[i + 1][0] != '-') input_files.push_back(argv[++i]);
            if (input_files.size() == before) throw std::runtime_error("Missing value for " + argument);
        } else if (const Option* option = find_option(argument)) {
            option->apply(settings, argument, next_value(argc, argv, i));
        } else {
            reject_unknown(argument);
        }
    }

    if (!input_files.empty()) {
        warn_unusual_extensions(input_files);
        settings.input_files = std::accumulate(
            std::next(input_files.begin()), input_files.end(), input_files.front(),
            [](const std::string& list, const std::string& file) { return list + " " + file; });
    }
    if (settings.input_files.empty() && settings.graph_input.empty())
        throw std::runtime_error("No input provided. Use --input-files <file1> [file2] or --graph <path>");

    apply_defaults(settings);
    return result;
}
