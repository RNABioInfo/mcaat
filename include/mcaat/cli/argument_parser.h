#ifndef MCAAT_CLI_ARGUMENT_PARSER_H_
#define MCAAT_CLI_ARGUMENT_PARSER_H_

#include "mcaat/config/settings.h"

/// Build Settings from the command line. Throws std::runtime_error on bad input.
Settings parse_arguments(int argc, char* argv[]);

#endif  // MCAAT_CLI_ARGUMENT_PARSER_H_
