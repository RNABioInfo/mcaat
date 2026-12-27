#ifndef MCAAT_COMMANDS_APPLICATION_H_
#define MCAAT_COMMANDS_APPLICATION_H_

namespace mcaat {

/// Routes the command line to a command and turns errors into exit codes.
int RunApplication(int argc, char** argv);

}  // namespace mcaat

#endif  // MCAAT_COMMANDS_APPLICATION_H_
