#include "commands/phage_curate_command.h"

#include <filesystem>
#include <iostream>
#include <memory>
#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "sdbg/sdbg.h"

#include "commands/pipeline.h"
#include "config/argument_parser.h"
#include "config/stopwatch.h"
#include "config/value_parser.h"
#include "crispr_arrays/array_file_reader.h"
#include "crispr_arrays/mapped_array.h"
#include "graph/graph_types.h"
#include "protospacers/phage_curator.h"
#include "protospacers/protospacer_finder.h"

namespace mcaat {

namespace fs = std::filesystem;

namespace {

constexpr char kUsage[] =
    "\nUsage: mcaat phage-curate --arrays <dir> --graph <path> [options]\n\n"
    "Required:\n"
    "  --arrays <dir>         Folder with CRISPR_Arrays_*.txt\n"
    "  --graph  <path>        Folder or path prefix of the graph from the same run\n\n"
    "Optional:\n"
    "  --output <dir>         Folder for the results  [default: same as --arrays]\n"
    "  --beam-width <n>       Has no effect yet  [default: 50]\n\n";

/// Minimum number of steps between entering and leaving a protospacer.
constexpr int kMinProtospacerSteps = 1;

/// Maximum length of an excerpt, including the protospacer.
constexpr int kMaxExcerptBp = 2500;

struct PhageCurateOptions {
    std::string arrays_dir;
    std::string graph_path;
    std::string output_dir;
    int beam_width = 50;  ///< accepted and shown, but the greedy extension does not use it
};

void RequireInputs(const PhageCurateOptions& options) {
    if (options.arrays_dir.empty()) throw std::runtime_error("phage-curate: --arrays is required");
    if (options.graph_path.empty()) throw std::runtime_error("phage-curate: --graph is required");
}

void PrintSummary(const PhageCurateOptions& options) {
    std::cout << "\nMCAAT  phage-curate\n\n"
              << "  ▸ Arrays      " << options.arrays_dir << "\n"
              << "  ▸ Graph       " << options.graph_path << "\n"
              << "  ▸ Output      " << options.output_dir << "\n"
              << "  ▸ Beam width  " << options.beam_width << "\n\n";
}

std::vector<MappedArray> MapArrays(const PhageCurateOptions& options, const SDBG& sdbg,
                                   const Stopwatch& stopwatch) {
    std::cout << "[2/3] Mapping arrays to graph...\n";
    std::vector<MappedArray> arrays = ReadMappedArraysFromFolder(options.arrays_dir, sdbg);
    if (arrays.empty()) {
        std::cout << "  No arrays found in " << options.arrays_dir << ".\n\n";
        return arrays;
    }
    std::cout << "      " << arrays.size() << " arrays mapped"
              << "  (" << stopwatch << " s)\n\n";
    return arrays;
}

/// The spacer paths of all arrays by the first node of their repeat.
RepeatToSpacers CollectSpacerPaths(const std::vector<MappedArray>& arrays) {
    RepeatToSpacers repeat_to_spacers;
    for (const MappedArray& array : arrays) {
        if (array.repeat_path.empty() || array.spacer_node_paths.empty()) continue;
        std::vector<NodePath>& spacers = repeat_to_spacers[array.repeat_path.front()];
        spacers.insert(spacers.end(), array.spacer_node_paths.begin(),
                       array.spacer_node_paths.end());
    }
    return repeat_to_spacers;
}

void WritePhageSequences(const PhageCurateOptions& options, SDBG& sdbg,
                         const std::vector<MappedArray>& arrays, const Stopwatch& stopwatch) {
    std::cout << "[3/3] Finding protospacers and extending them...\n";
    const RepeatToSpacers repeat_to_spacers = CollectSpacerPaths(arrays);
    const ProtospacerFinder finder(sdbg, repeat_to_spacers);
    const SpacerBoundaries& boundaries = finder.Boundaries();
    const GroupedPaths protospacer_paths =
        finder.FindProtospacerPaths(boundaries.entries, boundaries.exits, kMinProtospacerSteps);
    std::cout << "      protospacer search done  (" << stopwatch << " s)\n";

    const PhageCurator curator(sdbg, protospacer_paths, repeat_to_spacers);
    const std::string fasta = (fs::path(options.output_dir) / "ContiguousPaths.fasta").string();
    curator.WriteContiguousExcerpts(kMaxExcerptBp, fasta);
}

}  // namespace

int RunPhageCurate(int argc, char** argv) {
    PhageCurateOptions options;
    const auto set_beam_width = [&options](const std::string& name, const std::string& value) {
        options.beam_width = static_cast<int>(ParseCount(name, value, 1));
    };
    const std::optional<int> exit_code =
        ParseSubcommand(argc, argv, kUsage,
                        {TextOption({"--arrays", "-a"}, options.arrays_dir),
                         TextOption({"--graph", "-g"}, options.graph_path),
                         TextOption({"--output", "--output-folder"}, options.output_dir),
                         {{"--beam-width"}, set_beam_width}});
    if (exit_code) return *exit_code;

    RequireInputs(options);
    if (options.output_dir.empty()) options.output_dir = options.arrays_dir;
    fs::create_directories(options.output_dir);
    PrintSummary(options);

    const Stopwatch stopwatch;
    const std::unique_ptr<SDBG> sdbg = LoadPrebuiltGraph(options.graph_path, stopwatch);
    const std::vector<MappedArray> arrays = MapArrays(options, *sdbg, stopwatch);
    if (arrays.empty()) return 0;
    WritePhageSequences(options, *sdbg, arrays, stopwatch);

    std::cout << "\nOutput: " << options.output_dir << "\n\n";
    return 0;
}

}  // namespace mcaat
