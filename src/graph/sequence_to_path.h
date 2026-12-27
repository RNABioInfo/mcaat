#ifndef MCAAT_GRAPH_SEQUENCE_TO_PATH_H_
#define MCAAT_GRAPH_SEQUENCE_TO_PATH_H_

#include <string>

#include "sdbg/sdbg.h"

#include "graph/graph_types.h"

namespace mcaat {

/// Maps each k-mer of a DNA sequence (upper or lower case) to its node. K-mers with other
/// characters and k-mers that are not in the graph are skipped, so the path may have gaps.
NodePath SequenceToNodePath(const std::string& seq, const SDBG& sdbg);

/// The DNA sequence of a path: the k-mer of the first node plus the last base of each other node.
std::string NodePathToSequence(const NodePath& path, const SDBG& sdbg);

}  // namespace mcaat

#endif  // MCAAT_GRAPH_SEQUENCE_TO_PATH_H_
