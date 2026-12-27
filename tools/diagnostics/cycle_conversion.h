#ifndef MCAAT_DIAGNOSTICS_CYCLE_CONVERSION_H_
#define MCAAT_DIAGNOSTICS_CYCLE_CONVERSION_H_

#include <cstddef>
#include <optional>
#include <string>
#include <vector>

#include "sdbg/sdbg.h"

#include "config/settings.h"
#include "graph/graph_types.h"

namespace mcaat {

// Building blocks of the spacer order report. No program calls them yet, only the unit tests do.

/// The read files of a run. The second one exists only for paired reads.
struct ReadFiles {
    std::string first;                  ///< path of the first file
    std::optional<std::string> second;  ///< path of the second file
};

/// A CRISPR array as sequences, with the confidence (0 to 1) in the order of its spacers.
struct CrisprSystem {
    std::string sequence;              ///< the array without units that have a mutated repeat
    std::string repeat;                ///< the most frequent repeat
    std::vector<std::string> spacers;  ///< in array order
    float confidence_cycle_resolution = 1.0;  ///< see CycleOrder::constraint_confidence
    float confidence_topological_sort = 1.0;  ///< see CycleOrder::sort_confidence
};

/// The nodes that most cycles share, and the sequence they spell in the most typical cycle.
struct RepeatRegion {
    NodePath nodes;        ///< may contain a node several times
    std::string sequence;  ///< the repeat in the most typical cycle, then one or two spacer bases
};

/// Splits settings.input_files at its first space and prints the result.
ReadFiles SplitInputFiles(const Settings& settings);

/// All cycles of all start nodes in one list.
std::vector<NodePath> FlattenCycles(const CycleMap& cycles);

/// Total number of nodes in all cycles.
size_t CountCycleNodes(const std::vector<NodePath>& cycles);

/// Loads the graph with this path prefix and prints its nodes and edges in DOT format.
void PrintGraphAsDot(const std::string& graph_prefix);

/// Finds the repeat as the nodes that about 90% of the cycles contain (the limit is rounded to the
/// nearest whole number of cycles). Throws std::out_of_range when there is no cycle.
RepeatRegion FindRepeatRegion(const SDBG& sdbg, const std::vector<NodePath>& cycles);

/// Turns cycles in array order into repeat, spacers and full sequence. Every cycle has to start
/// with a repeat node; the repeat reaches in both directions to where the cycles branch off.
/// Throws std::out_of_range when there is no cycle.
CrisprSystem ReconstructSystem(const SDBG& sdbg, const std::vector<NodePath>& ordered_cycles);

}  // namespace mcaat

#endif  // MCAAT_DIAGNOSTICS_CYCLE_CONVERSION_H_
