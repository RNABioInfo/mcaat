#ifndef MCAAT_CLI_FIND_ARRAYS_COMMAND_H_
#define MCAAT_CLI_FIND_ARRAYS_COMMAND_H_

#include "mcaat/config/settings.h"

/// Record the settings of a run in <output_folder>/parameters.json.
void write_parameters_file(const Settings& settings);

/// Entry point of the default command: reads or graph in, CRISPR arrays out.
int run_find_arrays(int argc, char** argv);

#endif  // MCAAT_CLI_FIND_ARRAYS_COMMAND_H_
