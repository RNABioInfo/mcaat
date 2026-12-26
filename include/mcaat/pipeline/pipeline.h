#ifndef PIPELINE_H
#define PIPELINE_H

#include <vector>

#include "mcaat/cas/filtered_array.h"
#include "mcaat/config/settings.h"
#include "mcaat/pipeline/run_artifacts.h"
#include "sdbg/sdbg.h"

/// Create the output folder and register the intermediate files of this run.
void step_prepare_output(const Settings& settings, RunArtifacts& artifacts);

void step_build_graph(Settings& settings);

void step_load_graph(Settings& settings, SDBG& sdbg);

void step_find_cycles(Settings& settings);

void step_post_process(Settings& settings);

/**
 * @brief Map post-processed CRISPR arrays back to SDBG nodes.
 *
 * Reads all CRISPR_Arrays_*.txt files from settings.output_folder,
 * encodes each repeat/spacer sequence as k-mers, and looks up the
 * corresponding SDBG node IDs via IndexBinarySearch.  Returns a
 * vector of FilteredArray structs ready for CasWorkflow.
 */
std::vector<CRISPRPostProcessor::FilteredArray>
step_build_filtered_arrays(const Settings& settings, const SDBG& sdbg);

/// Delete the intermediate files this run created. Never touches other files.
void step_cleanup(RunArtifacts& artifacts);

#endif // PIPELINE_H
