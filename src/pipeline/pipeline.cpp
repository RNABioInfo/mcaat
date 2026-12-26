#include "mcaat/pipeline/pipeline.h"

#include <filesystem>
#include <iostream>

#include "mcaat/crispr_array/cycle_finder.h"
#include "mcaat/crispr_array/post_processing.h"
#include "mcaat/graph/array_to_nodes.h"
#include "mcaat/graph/sdbg_build.h"

void step_build_graph(Settings& settings) {
    SDBGBuild sdbg_build(settings);
}

void step_load_graph(Settings& settings, SDBG& sdbg) {
    const std::string load_path = settings.graph_prefix();
    std::cout << "  ▸ Loading graph: " << load_path << std::endl;
    sdbg.LoadFromFile(load_path.c_str());
    std::cout << "  ▸ Graph loaded  (" << sdbg.size() << " nodes, k=" << sdbg.k() << ")" << std::endl;
    settings.sdbg = &sdbg;
}

void step_find_cycles(Settings& settings) {
    CycleFinder cycle_finder(settings);
    std::cout << "  ▸ Raw cycle entries: " << cycle_finder.results.size() << " start nodes" << std::endl;
}

void step_post_process(Settings& settings) {
    PostProcessor processor(settings);
    processor.run_analysis();
}

std::vector<CRISPRPostProcessor::FilteredArray>
step_build_filtered_arrays(const Settings& settings, const SDBG& sdbg) {
    std::cout << "  ▸ Mapping CRISPR arrays to graph nodes..." << std::endl;
    auto arrays = BuildFilteredArraysFromDir(settings.output_folder, sdbg);
    std::cout << "  ▸ Mapped " << arrays.size() << " arrays" << std::endl;
    return arrays;
}

void step_prepare_output(const Settings& settings, RunArtifacts& artifacts) {
    std::filesystem::create_directories(settings.output_folder);
    if (settings.graph_input.empty()) artifacts.create_directory(settings.graph_folder);
    artifacts.create_directory(settings.cycles_folder);
    artifacts.track_file(std::filesystem::path(settings.output_folder) / "cycles.txt");
}

void step_cleanup(RunArtifacts& artifacts) {
    artifacts.remove_created();
    std::cout << "  ▸ Intermediate files removed" << std::endl;
}
