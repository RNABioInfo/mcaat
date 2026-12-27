#include "commands/application.h"

#include <exception>
#include <iostream>
#include <string>

#include "commands/detect_cas_command.h"
#include "commands/find_arrays_command.h"
#include "commands/phage_curate_command.h"

namespace mcaat {

int RunApplication(int argc, char** argv) {
    const std::string command = argc >= 2 ? argv[1] : "";
    try {
        if (command == "detect-cas-genes") return RunDetectCasGenes(argc - 1, argv + 1);
        if (command == "phage-curate") return RunPhageCurate(argc - 1, argv + 1);
        return RunFindArrays(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << "\nError: " << e.what() << "\n\n";
        return 1;
    }
}

}  // namespace mcaat
