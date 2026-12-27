#include "crispr_arrays/cycle_array_extractor.h"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <fstream>
#include <stdexcept>

#include "crispr_arrays/cycle_cover.h"
#include "graph/sequence_to_path.h"

namespace mcaat {

namespace {

constexpr size_t kMaxRepeatNodes = 26;
constexpr size_t kMinSpacerNodes = 23;
constexpr size_t kMinSpacerLength = 23;
constexpr size_t kMaxSpacerLength = 50;
constexpr size_t kMinCyclesPerGroup = 2;
constexpr std::ptrdiff_t kMinLongCycles = 3;
constexpr size_t kMinSpacersPerArray = 2;

/// A cycle without its last node ends this many bases after its last own base.
constexpr size_t kOpenCycleOverlap = kKmerSize - 2;

/// Number of nodes that every cycle contains.
size_t CountSharedNodes(const std::vector<NodePath>& cycles) {
    const NodeCounts cycles_per_node = CountCyclesPerNode(cycles);
    return std::count_if(cycles_per_node.begin(), cycles_per_node.end(), [&](const auto& entry) {
        return static_cast<size_t>(entry.second) == cycles.size();
    });
}

/// The parts between the separators, also the empty ones.
std::vector<std::string> SplitAt(const std::string& text, const std::string& separator) {
    std::vector<std::string> parts;
    size_t start = 0;
    for (size_t end = text.find(separator); end != std::string::npos;
         end = text.find(separator, start)) {
        parts.push_back(text.substr(start, end - start));
        start = end + separator.size();
    }
    parts.push_back(text.substr(start));
    return parts;
}

}  // namespace

CycleArrayExtractor::Result CycleArrayExtractor::ExtractArrays() const {
    Result result;
    for (const auto& [start_node, group] : cycles_) {
        if (group.size() < kMinCyclesPerGroup) continue;
        std::vector<NodePath> cycles = group;
        for (NodePath& cycle : cycles) {
            cycle.pop_back();
        }

        const std::string repeat = FindRepeat(cycles);
        if (repeat.empty()) continue;
        const std::vector<std::string> spacers = FindSpacers(cycles, repeat);
        if (spacers.size() < kMinSpacersPerArray) continue;
        result.spacer_count += static_cast<int>(spacers.size());
        result.spacers_by_repeat[repeat] = spacers;
    }
    return result;
}

int CycleArrayExtractor::WriteToFile(const std::string& path) const {
    std::ofstream out(path);
    if (!out) throw std::runtime_error("Failed to open file: " + path);
    const Result result = ExtractArrays();
    for (const auto& [repeat, spacers] : result.spacers_by_repeat) {
        out << "Repeat: " << repeat << "\nNumber of Spacers: " << spacers.size() << "\nSpacers:\n";
        for (const std::string& spacer : spacers) {
            out << spacer << "\n";
        }
        out << "----------------------------------\n";
    }
    return result.spacer_count;
}

/// Spells the shared start of the cycles. Empty when the group does not look like an array.
std::string CycleArrayExtractor::FindRepeat(const std::vector<NodePath>& cycles) const {
    const size_t repeat_size = CountSharedNodes(cycles);
    if (repeat_size == 0 || repeat_size > kMaxRepeatNodes) return "";
    const std::ptrdiff_t long_cycles = std::count_if(
        cycles.begin(), cycles.end(),
        [&](const NodePath& cycle) { return cycle.size() >= repeat_size + kMinSpacerNodes; });
    if (long_cycles < kMinLongCycles) return "";

    const auto longest =
        std::max_element(cycles.begin(), cycles.end(),
                         [](const NodePath& a, const NodePath& b) { return a.size() < b.size(); });
    return NodePathToSequence(NodePath(longest->begin(), longest->begin() + repeat_size), sdbg_);
}

std::vector<std::string> CycleArrayExtractor::FindSpacers(const std::vector<NodePath>& cycles,
                                                          const std::string& repeat) const {
    std::string joined_cycles;
    for (const NodePath& cycle : cycles) {
        const std::string sequence = NodePathToSequence(cycle, sdbg_);
        joined_cycles += sequence.substr(0, sequence.size() - kOpenCycleOverlap);
    }

    std::vector<std::string> spacers;
    for (const std::string& part : SplitAt(joined_cycles, repeat)) {
        if (part.size() >= kMinSpacerLength && part.size() <= kMaxSpacerLength) {
            spacers.push_back(part);
        }
    }
    return spacers;
}

}  // namespace mcaat
