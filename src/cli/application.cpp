#include "mcaat/cli/application.h"

#include <exception>
#include <iostream>
#include <string>

#include "mcaat/cli/detect_cas_command.h"
#include "mcaat/cli/find_arrays_command.h"
#include "mcaat/cli/phage_curate_command.h"

int run_application(int argc, char** argv) {
    const std::string command = argc >= 2 ? argv[1] : "";
    try {
        if (command == "detect-cas-genes") return run_detect_cas_genes(argc - 1, argv + 1);
        if (command == "phage-curate") return run_phage_curate(argc - 1, argv + 1);
        return run_find_arrays(argc, argv);
    } catch (const std::exception& e) {
        std::cerr << "\nError: " << e.what() << "\n\n";
        return 1;
    }
}
