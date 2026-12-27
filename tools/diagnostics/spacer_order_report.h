#ifndef MCAAT_DIAGNOSTICS_SPACER_ORDER_REPORT_H_
#define MCAAT_DIAGNOSTICS_SPACER_ORDER_REPORT_H_

#include <vector>

#include "sdbg/sdbg.h"

#include "config/settings.h"
#include "diagnostics/cycle_conversion.h"
#include "graph/graph_types.h"

namespace mcaat {

// Reports for developers. No program calls them yet, only the unit tests do.

/// Finds the reads that touch a cycle, as node paths, and prints how many there are.
std::vector<NodePath> FindReadsOfCycles(const std::vector<NodePath>& cycles,
                                        const Settings& settings, const SDBG& sdbg);

/// Orders the spacers of each CRISPR region with the help of the reads and prints every step.
/// Skips regions without reads or with fewer than three cycles. Invalidates the nodes of the graph
/// that are farther from all cycles than the first read has nodes.
std::vector<CrisprSystem> OrderSpacers(const std::vector<NodePath>& reads, SDBG& sdbg,
                                       const std::vector<NodePath>& cycles);

/// Prints how similar the systems are to the sequences in settings.benchmark_file, one per line.
void PrintBenchmarkComparison(const Settings& settings, const std::vector<CrisprSystem>& systems);

/// Prints the systems with a traffic light for the confidence in each of them.
void PrintConfidenceReport(const std::vector<CrisprSystem>& systems);

}  // namespace mcaat

#endif  // MCAAT_DIAGNOSTICS_SPACER_ORDER_REPORT_H_
