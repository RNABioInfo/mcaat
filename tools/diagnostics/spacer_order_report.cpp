#include "diagnostics/spacer_order_report.h"

#include <array>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <optional>
#include <string>
#include <utility>

#include "config/stopwatch.h"
#include "crispr_arrays/crispr_region.h"
#include "crispr_arrays/cycle_cover.h"
#include "crispr_arrays/spacer_ordering.h"
#include "crispr_arrays/spacer_similarity.h"
#include "io/fastq_reads.h"

namespace mcaat {

namespace {

constexpr size_t kMinCyclesPerRegion = 3;
constexpr size_t kMinOrderedCycles = 2;

// Limits below which a system gets a warning color.
constexpr size_t kMaxUnclearRepeatLength = 23;
constexpr double kLowConfidence = 0.5;
constexpr double kMediumConfidence = 0.75;
constexpr double kHighConfidence = 0.85;

/// Shares are printed in percent.
constexpr float kPercent = 100.0F;

enum ConfidenceLevel { kRed, kOrange, kYellow, kGreen, kLevelCount };

constexpr std::array<const char*, kLevelCount> kLevelSymbols = {"🔴", "🟠", "🟡", "🟢"};

/// One CRISPR region of the graph with everything needed to order its spacers.
struct Subproblem {
    CrisprRegion region;
    std::vector<NodePath> reads;
    std::vector<NodePath> cycles;
};

/// Sizes of the whole input, printed next to the part that a subproblem uses.
struct InputSize {
    size_t reads;
    size_t cycle_nodes;
};

void PrintElapsed(const Stopwatch& stopwatch) {
    std::cout << "\n⏳ Time elapsed: " << std::fixed << std::setprecision(2) << stopwatch.Seconds()
              << " seconds" << std::endl;
}

std::vector<Subproblem> SelectSubproblems(const std::vector<NodePath>& reads, SDBG& sdbg,
                                          const std::vector<NodePath>& cycles) {
    const std::vector<CrisprRegion> regions =
        ExtractCrisprRegions(sdbg, cycles, reads.front().size());
    std::cout << "  🔄 Filtering subproblems:" << std::endl;
    std::vector<Subproblem> subproblems;
    for (const CrisprRegion& region : regions) {
        Subproblem subproblem{region, SelectReads(region, reads),
                              RemoveRedundantCycles(SelectCycles(region, cycles))};
        // MEGAHIT also assembles the reverse complement of each region. It is the one without
        // relevant reads.
        if (subproblem.reads.empty() || subproblem.cycles.size() < kMinCyclesPerRegion) continue;
        subproblems.push_back(std::move(subproblem));
    }
    std::cout << "  ✅ Filtered out " << regions.size() - subproblems.size() << "/"
              << regions.size() << " subproblems" << std::endl;
    return subproblems;
}

void PrintSubproblem(const Subproblem& subproblem, const InputSize& input) {
    std::cout << "      🛈 Graph with " << subproblem.region.nodes.size() << " nodes and "
              << subproblem.region.edge_count << " edges" << std::endl;
    std::cout << "      🛈 Reads with " << subproblem.reads.size() << "/" << input.reads << " used"
              << std::endl;
    std::cout << "      🛈 Cycles with " << subproblem.cycles.size() << "/" << input.cycle_nodes
              << " used" << std::endl;
}

/// Orders the spacers of one region. Returns nothing when too few cycles can be ordered.
std::optional<CrisprSystem> SolveSubproblem(const Subproblem& subproblem, const SDBG& sdbg) {
    const CycleOrder order = OrderCycles(subproblem.reads, subproblem.cycles);
    std::cout << "      ▸ The order is ";
    for (const uint32_t cycle : order.cycle_indices) {
        std::cout << cycle << " ";
    }
    std::cout << std::endl;
    std::cout << "      ▸ Cycles were resolved with a confidence of " << std::fixed
              << std::setprecision(2) << (order.constraint_confidence * kPercent) << "%"
              << std::endl;
    std::cout << "      ▸ Topological sort has a confidence of "
              << (order.sort_confidence * kPercent) << "%" << std::endl;

    std::cout << "      ▸ Turning the cycle order into a node order" << std::endl;
    const std::vector<NodePath> ordered_cycles =
        ArrangeCycles(order.cycle_indices, subproblem.cycles);
    if (ordered_cycles.size() < kMinOrderedCycles) {
        std::cout << "      ▸ Node order is to short and is not processed further" << std::endl;
        return std::nullopt;
    }

    std::cout << "      ▸ Starting the filter process:" << std::endl;
    CrisprSystem system = ReconstructSystem(sdbg, ordered_cycles);
    system.confidence_cycle_resolution = order.constraint_confidence;
    system.confidence_topological_sort = order.sort_confidence;
    std::cout << "        ▸ Number of spacers: " << system.spacers.size() << std::endl;
    return system;
}

std::vector<std::string> ReadBenchmarkSequences(const std::string& path) {
    std::vector<std::string> sequences;
    std::ifstream in(path);
    if (!in) {
        std::cerr << "Error: Could not open benchmark file: " << path << "\n";
        return sequences;
    }
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty()) sequences.push_back(line);
    }
    std::cout << "Loaded " << sequences.size() << " benchmark sequences." << std::endl;
    return sequences;
}

/// Prints the comparison of one system. Returns the similarity (0 to 1), or nothing without match.
std::optional<float> CompareWithBenchmark(const CrisprSystem& system,
                                          const std::vector<std::string>& benchmark) {
    // Several systems may choose the same sequence, so the similarity is an upper bound.
    const std::string expected = FindMostSimilarSequence(system.sequence, benchmark);
    if (expected.empty()) {
        std::cout << "    ▸ No expected match for sequence: " << system.sequence << std::endl;
        return std::nullopt;
    }
    const float similarity = StringSimilarity(system.sequence, expected);
    std::cout << "    ▸ ≥" << std::fixed << std::setprecision(2) << (similarity * kPercent)
              << "% sequence similarity, with " << system.spacers.size() << " spacers, "
              << CountDuplicateSpacers(system.spacers, expected)
              << " duplicate spacers, confidence of cycle resolution: "
              << (system.confidence_cycle_resolution * kPercent)
              << "%, confidence of topological sort: "
              << (system.confidence_topological_sort * kPercent)
              << "%, and the repeat: " << system.repeat << ", and sequence: " << system.sequence
              << std::endl;
    return similarity;
}

ConfidenceLevel LevelOf(const CrisprSystem& system) {
    const auto below = [&](double limit) {
        return system.confidence_cycle_resolution < limit ||
               system.confidence_topological_sort < limit;
    };
    if (system.repeat.size() <= kMaxUnclearRepeatLength || below(kLowConfidence)) return kRed;
    if (below(kMediumConfidence)) return kOrange;
    if (below(kHighConfidence)) return kYellow;
    return kGreen;
}

void PrintLegend() {
    std::cout << "Each result has their own confidence score that can give some guidance of how "
                 "accurate the prediction is.\n"
                 "Take these predictions with a grain of salt:\n"
                 "  🔴: Many uncertainties, e.g. no clear repeat sequence, high spacer "
                 "contradictions\n"
                 "  🟠: Some uncertainties, e.g. some spacer positions are unclear and were "
                 "intuitively guessed\n"
                 "  🟡: Minor uncertainties\n"
                 "  🟢: Highly confident with the result\n"
                 "\n"
                 "----------------------------------------------"
              << std::endl;
}

}  // namespace

std::vector<NodePath> FindReadsOfCycles(const std::vector<NodePath>& cycles,
                                        const Settings& settings, const SDBG& sdbg) {
    const Stopwatch stopwatch;
    const ReadFiles files = SplitInputFiles(settings);
    std::vector<NodePath> reads = MapReads(sdbg, files.first, files.second, cycles);
    std::cout << "    ▸ Found " << reads.size() << " reads" << std::endl;
    if (reads.empty()) {
        std::cout << "══════════════════════════════════════════════" << std::endl;
    } else {
        PrintElapsed(stopwatch);
    }
    return reads;
}

std::vector<CrisprSystem> OrderSpacers(const std::vector<NodePath>& reads, SDBG& sdbg,
                                       const std::vector<NodePath>& cycles) {
    const Stopwatch stopwatch;
    std::cout << "  ▸ Splitting into subproblems" << std::endl;
    if (reads.empty()) {
        std::cout << "  ▸ No reads found, skipping spacer ordering" << std::endl;
        return {};
    }
    const std::vector<Subproblem> subproblems = SelectSubproblems(reads, sdbg, cycles);

    std::cout << "  🔄 Solving " << subproblems.size() << " subproblems..." << std::endl;
    const InputSize input{reads.size(), CountCycleNodes(cycles)};
    std::vector<CrisprSystem> systems;
    for (size_t i = 0; i < subproblems.size(); ++i) {
        std::cout << "    Subproblem " << i + 1 << "/" << subproblems.size() << ":" << std::endl;
        PrintSubproblem(subproblems[i], input);
        if (std::optional<CrisprSystem> system = SolveSubproblem(subproblems[i], sdbg)) {
            systems.push_back(std::move(*system));
        }
    }
    std::cout << "  ✅ Completed each subproblem" << std::endl;
    PrintElapsed(stopwatch);
    return systems;
}

void PrintBenchmarkComparison(const Settings& settings, const std::vector<CrisprSystem>& systems) {
    const Stopwatch stopwatch;
    const std::vector<std::string> benchmark = ReadBenchmarkSequences(settings.benchmark_file);
    std::cout << "  ▸ " << systems.size() << " crispr sequences are found and benchmarked using "
              << benchmark.size() << " sequences" << std::endl;

    size_t unmatched = 0;
    float similarity_sum = 0.0;
    for (const CrisprSystem& system : systems) {
        const std::optional<float> similarity = CompareWithBenchmark(system, benchmark);
        if (similarity) {
            similarity_sum += *similarity;
        } else {
            ++unmatched;
        }
    }
    const float average = similarity_sum / static_cast<float>(systems.size() - unmatched);
    std::cout << "  ▸ The average sequence similarity is " << std::fixed << std::setprecision(2)
              << (average * kPercent) << "% with " << unmatched << "/" << systems.size()
              << " ignored" << std::endl;
    PrintElapsed(stopwatch);
}

void PrintConfidenceReport(const std::vector<CrisprSystem>& systems) {
    PrintLegend();
    std::array<int, kLevelCount> counts{};
    for (const CrisprSystem& system : systems) {
        const ConfidenceLevel level = LevelOf(system);
        ++counts[level];
        std::cout << "  " << kLevelSymbols[level] << " repeat: " << system.repeat
                  << ", sequence: " << system.sequence << std::endl;
    }
    std::cout << std::endl;
    std::cout << "  ▸ " << systems.size() << " CRISPR Arrays were found with ";
    for (size_t level = 0; level < kLevelCount; ++level) {
        std::cout << (level == 0 ? "" : ", ") << kLevelSymbols[level] << " (" << counts[level]
                  << "/" << systems.size() << ")";
    }
    std::cout << std::endl;
}

}  // namespace mcaat
