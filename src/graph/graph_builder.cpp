#include "graph/graph_builder.h"

#include <fcntl.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <omp.h>
#include <stdexcept>
#include <string>
#include <unistd.h>

#include "sequence/io/sequence_lib.h"

#include "config/text.h"
#include "config/value_parser.h"
#include "graph/graph_types.h"

namespace mcaat {

namespace fs = std::filesystem;

namespace {

/// 1 keeps every k-mer; rare ones are filtered later by their multiplicity.
constexpr int kMinKmerFrequency = 1;

constexpr char kSeparator[] = "\n-----------------------------------------\n";

/// Sends stderr to /dev/null and restores it, also when an exception is thrown.
class StderrSilencer {
  public:
    StderrSilencer() : saved_(dup(STDERR_FILENO)) {
        const int devnull = open("/dev/null", O_WRONLY);
        dup2(devnull, STDERR_FILENO);
        close(devnull);
    }
    ~StderrSilencer() {
        dup2(saved_, STDERR_FILENO);
        close(saved_);
    }
    StderrSilencer(const StderrSilencer&) = delete;
    StderrSilencer& operator=(const StderrSilencer&) = delete;

  private:
    int saved_;
};

/// Path prefix of MEGAHIT's binary copy of the reads.
std::string ReadLibraryPrefix(const Settings& settings) {
    return settings.graph_folder + "/outfile_prefix";
}

/// Creates the folder with its parents. Returns false when that is not possible.
bool CreateGraphFolder(const fs::path& folder) {
    std::cout << "Directory: " << folder.string() << std::endl;
    try {
        if (fs::exists(folder)) {
            std::cout << "Directory already exists: " << folder << std::endl;
        } else {
            fs::create_directories(folder);
            std::cout << "Directories created: " << folder << std::endl;
        }
    } catch (const fs::filesystem_error& e) {
        std::cerr << "Error creating directories: " << e.what() << "\n";
        return false;
    }
    return true;
}

/// MEGAHIT's name for the kind of input: "pe" for paired files, "se" for a single one.
std::string LibraryType(const std::string& input_files) {
    return SplitWords(input_files).size() > 1 ? "pe" : "se";
}

/// Writes MEGAHIT's list of input files. Returns its path, empty when it cannot be written.
std::string WriteLibraryFile(const Settings& settings) {
    const fs::path folder(settings.graph_folder);
    if (!CreateGraphFolder(folder)) return "";

    const fs::path library_path = folder / "data.lib";
    std::ofstream out(library_path);
    if (!out) {
        std::cerr << "Error creating file: " << library_path << "\n";
        return "";
    }
    out << "#lib file for the SDBG from " << settings.input_files << "\n"
        << LibraryType(settings.input_files) << " " << settings.input_files;
    std::cout << "Saved lib to file " << library_path << std::endl;
    return library_path.string();
}

/// Converts the input reads to MEGAHIT's binary format.
void BuildReadLibrary(const Settings& settings) {
    const std::string library_path = WriteLibraryFile(settings);
    const std::string prefix = ReadLibraryPrefix(settings);
    std::cout << "Building the library: buildlib " << library_path << " " << prefix << " "
              << std::endl;
    SequenceLibCollection::Build(library_path, prefix);
}

/// Runs MEGAHIT's read2sdbg, see main_read2sdbg in libs/megahit/src/main_sdbg_build.cpp.
void RunRead2Sdbg(const Read2SdbgOption& options) {
    if (options.host_mem == 0) {
        throw std::runtime_error(
            "Could not start the graph construction: Please specify the host memory!");
    }

    SeqPkgWithSolidMarker reads;
    // Each stage is a block of its own, so its memory is free before the next one starts.
    {
        Read2SdbgS1 find_solid_kmers(options, &reads);
        if (options.solid_threshold > 1) {
            find_solid_kmers.Run();
        } else {
            find_solid_kmers.Initialize();
        }
    }
    {
        Read2SdbgS2 build_graph(options, &reads);
        build_graph.Run();
    }
}

}  // namespace

void BuildGraphFiles(const Settings& settings) {
    // Hides MEGAHIT's log.
    const StderrSilencer silencer;

    std::cout << kSeparator << std::endl;
    std::cout << "2. Building the SDBG: " << std::endl;
    BuildReadLibrary(settings);
    RunRead2Sdbg(MakeRead2SdbgOptions(settings));
    std::cout << kSeparator << std::endl;
}

Read2SdbgOption MakeRead2SdbgOptions(const Settings& settings) {
    Read2SdbgOption options;
    options.k = kKmerSize;
    options.solid_threshold = kMinKmerFrequency;
    // MEGAHIT expects bytes. The setting is in GB.
    options.host_mem = static_cast<double>(GbToBytes(settings.ram));
    options.n_threads =
        settings.threads == 0 ? omp_get_max_threads() : static_cast<int>(settings.threads);
    options.read_lib_file = ReadLibraryPrefix(settings);
    options.output_prefix = settings.graph_folder + kGraphFileStem;
    return options;
}

}  // namespace mcaat
