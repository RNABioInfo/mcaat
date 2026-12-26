#ifndef MCAAT_CLI_ARGUMENT_PARSER_H_
#define MCAAT_CLI_ARGUMENT_PARSER_H_

#include <string>

#include "mcaat/config/settings.h"

struct ParsedArguments {
    Settings settings;
    bool show_help = false;
};

/**
 * Read the command line of the default command. Nothing is written to disk.
 *
 * Order of precedence: command line, settings file (--settings), default.
 * Throws std::runtime_error for an unknown option, a stray argument, a missing
 * value or a value that is not entirely valid.
 */
ParsedArguments parse_arguments(int argc, const char* const argv[]);

/// Usage text. The defaults come from Settings, so they always match the program.
std::string help_text();

#endif  // MCAAT_CLI_ARGUMENT_PARSER_H_
