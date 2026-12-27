#ifndef MCAAT_CONFIG_ARGUMENT_PARSER_H_
#define MCAAT_CONFIG_ARGUMENT_PARSER_H_

#include <functional>
#include <optional>
#include <string>
#include <vector>

#include "config/settings.h"

namespace mcaat {

/// What the command line of the default command asks for.
struct ParsedArguments {
    Settings settings;       ///< defaults, settings file and command line combined
    bool show_help = false;  ///< --help was given, so the settings are incomplete
};

/// An option of a subcommand. It takes one value.
struct SubcommandOption {
    std::vector<std::string> names;  ///< all spellings, such as "--arrays" and "-a"

    /// Receives the spelling that was used and the value.
    std::function<void(const std::string& name, const std::string& value)> apply;
};

/// Reads the command line of the default command. Nothing is written to disk.
/// Order of precedence: command line, settings file (--settings), default. Throws
/// std::runtime_error for an unknown option, a stray argument, a missing or invalid value, a
/// settings file that cannot be opened, or when neither reads nor a graph is given.
ParsedArguments ParseArguments(int argc, const char* const argv[]);

/// Usage text. The defaults come from Settings, except those of output folder, RAM and threads.
std::string HelpText();

/// Option that stores its value unchanged. The target must outlive the option.
SubcommandOption TextOption(const std::vector<std::string>& names, std::string& target);

/// Reads the arguments of a subcommand; argv[0] is its name. Returns the exit code when nothing is
/// left to do: 0 after --help printed the usage, 1 after an unknown argument was reported.
std::optional<int> ParseSubcommand(int argc, const char* const argv[], const std::string& usage,
                                   const std::vector<SubcommandOption>& options);

}  // namespace mcaat

#endif  // MCAAT_CONFIG_ARGUMENT_PARSER_H_
