#ifndef MCAAT_CLI_DETECT_CAS_COMMAND_H_
#define MCAAT_CLI_DETECT_CAS_COMMAND_H_

#include <string>

struct CasDetectConfig {
    std::string arrays_dir;       // folder with CRISPR_Arrays_*.txt
    std::string graph_path;       // SDBG graph path (dir or prefix)
    std::string output_dir;       // where CAS_Systems_*.txt are written
    std::string profiles_dir;     // path to CasFinder-main/profiles/
    std::string rules_csv;        // path to mcaat/docs/_rules.csv
    double  min_score       = 0.15;
    int     beam_width      = 50;
    int     intergenic_max  = 2000;
    int     intergenic_min  = -100;
    int     max_cassette_bp = 40000;
    int     max_genes       = 10;
    bool    sensitivity     = false;
};

/// Read a key=value config file. Throws std::runtime_error when it cannot be opened.
CasDetectConfig parse_cas_config_file(const std::string& path);

/// Entry point of `mcaat detect-cas-genes`. argv[0] is the subcommand name.
int run_detect_cas_genes(int argc, char** argv);

#endif  // MCAAT_CLI_DETECT_CAS_COMMAND_H_
