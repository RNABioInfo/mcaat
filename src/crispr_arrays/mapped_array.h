#ifndef MCAAT_CRISPR_ARRAYS_MAPPED_ARRAY_H_
#define MCAAT_CRISPR_ARRAYS_MAPPED_ARRAY_H_

#include <string>
#include <vector>

#include "graph/graph_types.h"

namespace mcaat {

/// A CRISPR array mapped to the graph: the input of the Cas gene and protospacer searches.
struct MappedArray {
    std::string repeat_sequence;              ///< bases of the repeat
    NodePath repeat_path;                     ///< nodes of its k-mers in the graph, may be empty
    std::vector<NodePath> spacer_node_paths;  ///< one path per spacer, empty when not in the graph
};

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_MAPPED_ARRAY_H_
