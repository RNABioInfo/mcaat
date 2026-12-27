#include "config/argument_parser.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>

#include "config/system_info.h"
#include "config/text.h"

namespace mcaat {

namespace fs = std::filesystem;

namespace {

constexpr int kMaxTypoDistance = 3;
/// Threads left to the system by default.
constexpr size_t kReservedThreads = 2;
constexpr double kDefaultRamShare = 0.95;
/// Used when the system memory cannot be read.
constexpr double kFallbackRamGb = 4.0;
constexpr int kHelpUsageWidth = 33;

// Option names that are needed in more than one place.
constexpr char kInputFilesOption[] = "--input-files";
constexpr char kGraphOption[] = "--graph";
constexpr char kBenchmarkOption[] = "--benchmark";
constexpr char kSettingsOption[] = "--settings";
constexpr char kHelpOption[] = "--help";

// Placeholders for the values in the help.
constexpr char kPathValue[] = "<path>";
constexpr char kSwitchValue[] = "<true|false>";

struct Option {
    std::vector<std::string> names;  ///< the first one is shown in the help
    std::string value_name;
    std::string description;
    std::string settings_key;
};

std::string OnOff(bool value) {
    return value ? "true" : "false";
}

std::string WithDefault(const std::string& description, const std::string& value) {
    return description + "  [default: " + value + "]";
}

std::vector<Option> RunOptions() {
    return {
        {{kGraphOption}, kPathValue, "Folder or path prefix of an existing graph", "graph"},
        {{"--output-folder", "--output_folder"},
         kPathValue,
         WithDefault("Folder for the results", "mcaat_run_<date>_<time>"),
         "output-folder"},
        {{"--ram"},
         "<amount>",
         WithDefault("Memory limit for building the graph, at least 1G. Units: B, K, M, G",
                     "95% of system RAM"),
         "ram"},
        {{"--threads", "--thread"},
         "<num>",
         WithDefault("Number of threads. Does not affect the results", "CPU threads - 2"),
         "threads"},
    };
}

std::vector<Option> SearchOptions() {
    const Settings defaults;
    const Settings::CycleFinderSettings& cycle = defaults.cycle_finder_settings;
    const Settings::DnaSequenceSettings& dna = defaults.dna_sequence_settings;
    const auto number_option = [](const std::string& name, const std::string& description,
                                  uint64_t default_value, const std::string& settings_key) {
        return Option{
            {name}, "<int>", WithDefault(description, std::to_string(default_value)), settings_key};
    };
    return {
        number_option("--cycle-max-length", "Maximum cycle length", cycle.cycle_max_length,
                      "cycle-max-length"),
        number_option("--cycle-min-length", "Minimum cycle length", cycle.cycle_min_length,
                      "cycle-min-length"),
        number_option("--threshold-multiplicity",
                      "Start the search only at k-mers seen more often than this",
                      cycle.threshold_multiplicity, "threshold-multiplicity"),
        {{"--low-abundance"},
         kSwitchValue,
         WithDefault("Keep k-mers seen only once", OnOff(cycle.low_abundance)),
         "low-abundance"},
        {{"--autoclean"},
         kSwitchValue,
         WithDefault("Remove the intermediate files after the run", OnOff(defaults.autoclean)),
         "autoclean"},
        number_option("--min-spacer-len", "Minimum spacer length", dna.spacer_min_length,
                      "spacer-min-length"),
        number_option("--max-spacer-len", "Maximum spacer length", dna.spacer_max_length,
                      "spacer-max-length"),
        number_option("--min-repeat-len", "Minimum repeat length", dna.repeat_min_length,
                      "repeat-min-length"),
        number_option("--max-repeat-len", "Maximum repeat length", dna.repeat_max_length,
                      "repeat-max-length"),
    };
}

/// All options that take one value, in the order of the help.
const std::vector<Option>& ValueOptions() {
    static const std::vector<Option> kOptions = [] {
        std::vector<Option> options = RunOptions();
        for (const Option& option : SearchOptions()) {
            options.push_back(option);
        }
        // These two are not keys of the settings file, see ApplyOption().
        options.push_back(
            {{kBenchmarkOption}, "<file>", "File with expected sequences. Not used yet", ""});
        options.push_back(
            {{kSettingsOption}, kPathValue, "Settings file. Command-line options override it", ""});
        return options;
    }();
    return kOptions;
}

bool IsInputOption(const std::string& argument) {
    return argument == kInputFilesOption || argument == "--input_files" || argument == "-i";
}

bool IsHelpOption(const std::string& argument) {
    return argument == kHelpOption || argument == "-h";
}

bool Contains(const std::vector<std::string>& names, const std::string& name) {
    return std::find(names.begin(), names.end(), name) != names.end();
}

/// First option with this name, or nullptr.
template <typename NamedOption>
const NamedOption* FindOption(const std::vector<NamedOption>& options, const std::string& name) {
    for (const NamedOption& option : options) {
        if (Contains(option.names, name)) return &option;
    }
    return nullptr;
}

[[noreturn]] void RejectUnknown(const std::string& argument) {
    std::vector<std::string> names = {kInputFilesOption, kHelpOption};
    for (const Option& option : ValueOptions()) {
        names.push_back(option.names.front());
    }
    const auto closest = std::min_element(
        names.begin(), names.end(), [&](const std::string& a, const std::string& b) {
            return EditDistance(argument, a) < EditDistance(argument, b);
        });
    std::string message = "Unknown argument: " + argument;
    if (EditDistance(argument, *closest) <= kMaxTypoDistance) {
        message += " (did you mean " + *closest + "?)";
    }
    throw std::runtime_error(message + ". See mcaat --help");
}

[[noreturn]] void RejectMissingValue(const std::string& option) {
    throw std::runtime_error("Missing value for " + option);
}

/// Walks through the arguments after the program name.
class ArgumentReader {
  public:
    ArgumentReader(int argc, const char* const argv[])
        : arguments_(argv + std::min(argc, 1), argv + argc) {}

    bool HasNext() const { return next_ < arguments_.size(); }

    std::string Next() { return arguments_[next_++]; }

    /// The value of the option that Next() returned last.
    std::string NextValue(const std::string& option) {
        if (!HasNext() || StartsWith(arguments_[next_], "--")) RejectMissingValue(option);
        return Next();
    }

    /// All values of an option that takes a list.
    std::vector<std::string> NextValues(const std::string& option) {
        std::vector<std::string> values;
        while (HasNext() && !StartsWith(arguments_[next_], "-")) {
            values.push_back(Next());
        }
        if (values.empty()) RejectMissingValue(option);
        return values;
    }

  private:
    std::vector<std::string> arguments_;
    size_t next_ = 0;
};

/// Loads the settings files. Stops as soon as the help is requested.
ParsedArguments LoadSettingsFiles(ArgumentReader reader) {
    ParsedArguments result;
    while (reader.HasNext()) {
        const std::string argument = reader.Next();
        if (IsHelpOption(argument)) {
            result.show_help = true;
            return result;
        }
        if (argument != kSettingsOption) continue;
        const std::string path = reader.NextValue(argument);
        if (!result.settings.LoadFromFile(path)) {
            throw std::runtime_error("Could not load settings from " + path);
        }
    }
    return result;
}

void ApplyOption(Settings& settings, const Option& option, const std::string& name,
                 const std::string& value) {
    if (option.names.front() == kBenchmarkOption) settings.benchmark_file = value;
    // --settings needs nothing here, LoadSettingsFiles() has read the file already.
    if (!option.settings_key.empty()) settings.Assign(option.settings_key, value, name);
}

void WarnUnusualExtensions(const std::vector<std::string>& files) {
    static const std::set<std::string> kKnown = {".fa", ".fasta", ".fq", ".fastq", ".gz"};
    for (const std::string& file : files) {
        if (kKnown.count(fs::path(file).extension().string()) == 0) {
            std::cerr << "Warning: " << file
                      << " has an unexpected extension, expected FASTA/FASTQ "
                         "(.fa/.fasta/.fq/.fastq/.gz)\n";
        }
    }
}

/// Applies all options. Input files replace those of the settings file.
void ApplyOptions(ArgumentReader reader, Settings& settings) {
    std::vector<std::string> input_files;
    while (reader.HasNext()) {
        const std::string argument = reader.Next();
        if (IsInputOption(argument)) {
            for (const std::string& file : reader.NextValues(argument)) {
                input_files.push_back(file);
            }
        } else if (const Option* option = FindOption(ValueOptions(), argument)) {
            ApplyOption(settings, *option, argument, reader.NextValue(argument));
        } else {
            RejectUnknown(argument);
        }
    }
    if (input_files.empty()) return;
    WarnUnusualExtensions(input_files);
    settings.SetInputFiles(input_files);
}

double DefaultRamGb() {
    const double ram_gb = TotalSystemRamGb() * kDefaultRamShare;
    if (ram_gb >= kMinRamGb) return ram_gb;
    std::cerr << "Warning: could not read the system RAM, using 4G\n";
    return kFallbackRamGb;
}

void ApplyDefaults(Settings& settings) {
    if (settings.output_folder.empty()) {
        settings.output_folder = "mcaat_run_" + FormatLocalTime(kFileNameTimeFormat);
    }
    const fs::path output(settings.output_folder);
    if (settings.graph_folder.empty()) settings.graph_folder = (output / "graph").string();
    if (settings.cycles_folder.empty()) settings.cycles_folder = (output / "cycles").string();
    if (settings.output_file.empty()) {
        settings.output_file = (output / "CRISPR_Arrays.txt").string();
    }
    if (settings.threads == 0) {
        const size_t available = settings.MaxThreads();
        settings.threads = available > kReservedThreads ? available - kReservedThreads : 1;
    }
    if (settings.ram == 0.0) settings.ram = DefaultRamGb();
}

std::string HelpLine(const std::string& usage, const std::string& description) {
    std::ostringstream out;
    out << "  " << std::left << std::setw(kHelpUsageWidth) << usage << " " << description << "\n";
    return out.str();
}

}  // namespace

ParsedArguments ParseArguments(int argc, const char* const argv[]) {
    const ArgumentReader reader(argc, argv);

    // The settings file comes first, so that every command-line option can override it.
    ParsedArguments result = LoadSettingsFiles(reader);
    if (result.show_help) return result;

    Settings& settings = result.settings;
    ApplyOptions(reader, settings);
    if (settings.input_files.empty() && settings.graph_input.empty()) {
        throw std::runtime_error(
            "No input provided. Use --input-files <file1> [file2] or --graph <path>");
    }

    ApplyDefaults(settings);
    return result;
}

std::string HelpText() {
    std::string text =
        "Usage:\n"
        "  mcaat --input-files <file1> [file2] [options]\n"
        "  mcaat --graph <path> [options]\n"
        "  mcaat detect-cas-genes --help\n"
        "  mcaat phage-curate --help\n"
        "\nInput (reads or a graph):\n" +
        HelpLine("--input-files <file1> [file2]",
                 "One or two FASTA or FASTQ files, plain or gzipped");
    for (const Option& option : ValueOptions()) {
        text += HelpLine(option.names.front() + " " + option.value_name, option.description);
        if (option.names.front() == kGraphOption) text += "\nOptions:\n";
    }
    return text + HelpLine("--help, -h", "Show this message") + "\n";
}

SubcommandOption TextOption(const std::vector<std::string>& names, std::string& target) {
    return {names, [&target](const std::string&, const std::string& value) { target = value; }};
}

std::optional<int> ParseSubcommand(int argc, const char* const argv[], const std::string& usage,
                                   const std::vector<SubcommandOption>& options) {
    ArgumentReader reader(argc, argv);
    while (reader.HasNext()) {
        const std::string argument = reader.Next();
        const SubcommandOption* option = FindOption(options, argument);
        if (option != nullptr && reader.HasNext()) {
            option->apply(argument, reader.Next());
        } else if (IsHelpOption(argument)) {
            std::cout << usage;
            return 0;
        } else {
            std::cerr << "Unknown argument: " << argument << "\n";
            return 1;
        }
    }
    return std::nullopt;
}

}  // namespace mcaat
