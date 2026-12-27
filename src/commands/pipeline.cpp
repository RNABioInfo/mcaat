#include "commands/pipeline.h"

#include <filesystem>
#include <iostream>

#include "crispr_arrays/array_builder.h"
#include "crispr_arrays/cycle_finder.h"
#include "graph/graph_builder.h"
#include "graph/graph_types.h"

namespace mcaat {

namespace fs = std::filesystem;

namespace {

std::unique_ptr<SDBG> ReadGraph(const std::string& prefix) {
    auto sdbg = std::make_unique<SDBG>();
    sdbg->LoadFromFile(prefix.c_str());
    return sdbg;
}

}  // namespace

RunArtifacts PrepareOutput(const Settings& settings) {
    RunArtifacts artifacts;
    fs::create_directories(settings.output_folder);
    if (settings.graph_input.empty()) artifacts.CreateDirectory(settings.graph_folder);
    artifacts.CreateDirectory(settings.cycles_folder);
    artifacts.TrackFile(fs::path(settings.output_folder) / kCyclesFileName);
    return artifacts;
}

void BuildGraph(const Settings& settings) {
    BuildGraphFiles(settings);
}

std::unique_ptr<SDBG> LoadGraph(const Settings& settings) {
    const std::string prefix = settings.GraphPrefix();
    std::cout << "  ▸ Loading graph: " << prefix << std::endl;
    std::unique_ptr<SDBG> sdbg = ReadGraph(prefix);
    std::cout << "  ▸ Graph loaded  (" << sdbg->size() << " nodes, k=" << sdbg->k() << ")"
              << std::endl;
    return sdbg;
}

std::unique_ptr<SDBG> LoadPrebuiltGraph(const std::string& graph_path, const Stopwatch& stopwatch) {
    std::cout << "[1/3] Loading graph...\n";
    std::unique_ptr<SDBG> sdbg = ReadGraph(GraphPrefixOf(graph_path));
    std::cout << "      " << sdbg->size() << " nodes  k=" << sdbg->k() << "  (" << stopwatch
              << " s)\n\n";
    return sdbg;
}

void FindCycles(const Settings& settings, SDBG& sdbg) {
    const CycleMap cycles = CycleFinder(settings, sdbg).Run();
    std::cout << "  ▸ Raw cycle entries: " << cycles.size() << " start nodes" << std::endl;
}

void BuildArrays(const Settings& settings) {
    ArrayBuilder(settings).Run();
}

void RemoveIntermediateFiles(RunArtifacts& artifacts) {
    artifacts.RemoveCreated();
    std::cout << "  ▸ Intermediate files removed" << std::endl;
}

}  // namespace mcaat
