#ifndef MCAAT_COMMANDS_PIPELINE_H_
#define MCAAT_COMMANDS_PIPELINE_H_

#include <memory>
#include <string>

#include "sdbg/sdbg.h"

#include "commands/run_artifacts.h"
#include "config/settings.h"
#include "config/stopwatch.h"

namespace mcaat {

/// Creates the output folder and registers the intermediate files of this run.
RunArtifacts PrepareOutput(const Settings& settings);

/// Builds the de Bruijn graph of the input files in the graph folder.
void BuildGraph(const Settings& settings);

/// Loads the graph of a run: the one it was given, or the one that BuildGraph() wrote.
std::unique_ptr<SDBG> LoadGraph(const Settings& settings);

/// Loads the graph of an earlier run, given as a folder or as a prefix, as stage 1 of a subcommand.
std::unique_ptr<SDBG> LoadPrebuiltGraph(const std::string& graph_path, const Stopwatch& stopwatch);

/// Finds the cycles in the graph and writes them to cycles.txt. Invalidates nodes of the graph.
void FindCycles(const Settings& settings, SDBG& sdbg);

/// Turns the cycles in cycles.txt into CRISPR arrays and writes the array files.
void BuildArrays(const Settings& settings);

/// Deletes the intermediate files this run created. Never touches other files.
void RemoveIntermediateFiles(RunArtifacts& artifacts);

}  // namespace mcaat

#endif  // MCAAT_COMMANDS_PIPELINE_H_
