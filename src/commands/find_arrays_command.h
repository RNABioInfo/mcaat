#ifndef MCAAT_COMMANDS_FIND_ARRAYS_COMMAND_H_
#define MCAAT_COMMANDS_FIND_ARRAYS_COMMAND_H_

namespace mcaat {

/// Entry point of the default command, which finds CRISPR arrays in reads or in a graph.
int RunFindArrays(int argc, char** argv);

}  // namespace mcaat

#endif  // MCAAT_COMMANDS_FIND_ARRAYS_COMMAND_H_
