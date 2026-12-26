#ifndef PIPELINE_H
#define PIPELINE_H

#include <vector>

#include "mcaat/cas/filtered_array.h"
#include "mcaat/config/settings.h"
#include "sdbg/sdbg.h"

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

void step_cleanup(const Settings& settings);

#endif // PIPELINE_H
