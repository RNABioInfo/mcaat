#ifndef MCAAT_GRAPH_GRAPH_BUILDER_H_
#define MCAAT_GRAPH_GRAPH_BUILDER_H_

#include "sorting/read_to_sdbg.h"

#include "config/settings.h"

namespace mcaat {

/// Builds the succinct de Bruijn graph of the input reads with MEGAHIT and writes its files to
/// settings.graph_folder.
void BuildGraphFiles(const Settings& settings);

/// Options for MEGAHIT's read2sdbg step. The memory limit is in bytes.
Read2SdbgOption MakeRead2SdbgOptions(const Settings& settings);

}  // namespace mcaat

#endif  // MCAAT_GRAPH_GRAPH_BUILDER_H_
