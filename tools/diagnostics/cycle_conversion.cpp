#include "diagnostics/cycle_conversion.h"

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <unordered_map>
#include <unordered_set>

#include "config/text.h"
#include "graph/graph_neighbors.h"
#include "graph/sequence_to_path.h"

namespace mcaat {

namespace {

/// Share of the cycles that contain a repeat node.
constexpr double kMinRepeatShare = 0.9;

/// A node seen while walking through the repeat of a cycle.
struct RepeatStep {
    uint64_t node;
    bool in_repeat;  ///< false for the spacer node right behind the repeat
};

NodeCounts CountNodes(const std::vector<NodePath>& cycles) {
    NodeCounts counts;
    for (const NodePath& cycle : cycles) {
        for (const uint64_t node : cycle) {
            ++counts[node];
        }
    }
    return counts;
}

/// Walks through the repeat of a cycle, which starts behind the first spacer node. The repeat may
/// wrap around the end of the cycle, so the walk goes through the cycle twice:
/// SSSRRRSSS SSSRRRSSS or RRRSSSRRR RRRSSSRRR.
template <typename IsRepeatNode>
std::vector<RepeatStep> WalkRepeat(const NodePath& cycle, IsRepeatNode is_repeat_node) {
    std::vector<RepeatStep> steps;
    bool passed_spacer = false;
    for (int round = 0; round < 2; ++round) {
        for (const uint64_t node : cycle) {
            const bool in_repeat = is_repeat_node(node);
            if (in_repeat && passed_spacer) steps.push_back({node, true});
            if (in_repeat) continue;
            passed_spacer = true;
            if (steps.empty()) continue;
            steps.push_back({node, false});
            break;
        }
    }
    return steps;
}

/// The nodes that at least min_count cycles contain. A node may occur several times.
NodePath CollectRepeatNodes(const std::vector<NodePath>& cycles, const NodeCounts& counts,
                            int min_count) {
    NodePath repeat_nodes;
    NodeSet seen;
    for (const NodePath& cycle : cycles) {
        const std::vector<RepeatStep> steps =
            WalkRepeat(cycle, [&](uint64_t node) { return counts.at(node) >= min_count; });
        for (const RepeatStep& step : steps) {
            if (step.in_repeat && !seen.insert(step.node).second) repeat_nodes.push_back(step.node);
        }
        for (const auto& [node, count] : counts) {
            if (count >= min_count) repeat_nodes.push_back(node);
        }
    }
    return repeat_nodes;
}

/// The cycle whose repeat nodes occur most often in all cycles. The first one wins a tie.
const NodePath& MostTypicalCycle(const std::vector<NodePath>& cycles, const NodeCounts& counts,
                                 const NodeSet& repeat_nodes) {
    int best_score = 0;
    size_t best_index = 0;
    for (size_t i = 0; i < cycles.size(); ++i) {
        int score = 0;
        for (const uint64_t node : cycles[i]) {
            if (repeat_nodes.count(node) != 0) score += counts.at(node);
        }
        if (score > best_score) {
            best_score = score;
            best_index = i;
        }
    }
    return cycles.at(best_index);
}

size_t ShortestCycleLength(const std::vector<NodePath>& cycles) {
    size_t shortest = cycles.at(0).size();
    for (const NodePath& cycle : cycles) {
        shortest = std::min(shortest, cycle.size());
    }
    return shortest;
}

/// Whether the cycles have different bases this many nodes to the right or left of their start.
bool BranchesAt(const SDBG& sdbg, const std::vector<NodePath>& cycles, size_t distance,
                Direction direction) {
    std::unordered_set<char> bases;
    for (const NodePath& cycle : cycles) {
        if (direction == Direction::kForward) {
            bases.insert(NodePathToSequence({cycle.at(distance)}, sdbg).front());
        } else {
            bases.insert(NodePathToSequence({cycle.at(cycle.size() - distance - 1)}, sdbg).back());
        }
    }
    return bases.size() > 1;
}

/// Distance from the start at which the cycles branch off for more than one base, or 0. A single
/// different base is a point mutation inside the repeat.
size_t RepeatExtension(const SDBG& sdbg, const std::vector<NodePath>& cycles, Direction direction) {
    const size_t shortest = ShortestCycleLength(cycles);
    for (size_t distance = 0; distance + 1 < shortest; ++distance) {
        if (BranchesAt(sdbg, cycles, distance, direction) &&
            BranchesAt(sdbg, cycles, distance + 1, direction)) {
            return distance;
        }
    }
    return 0;
}

/// The most frequent text; empty without texts.
std::string MostCommon(const std::vector<std::string>& texts) {
    std::unordered_map<std::string, int> counts;
    for (const std::string& text : texts) {
        ++counts[text];
    }
    std::string most_common;
    int max_count = 0;
    for (const auto& [text, count] : counts) {
        if (count <= max_count) continue;
        max_count = count;
        most_common = text;
    }
    return most_common;
}

}  // namespace

ReadFiles SplitInputFiles(const Settings& settings) {
    const std::string& files = settings.input_files;
    // Not SplitWords(): everything behind the first space is the second path, as in older versions.
    const size_t space = files.find(' ');
    if (space == std::string::npos) {
        std::cout << "  ▸ Only one fastq file provided located at " << files << std::endl;
        return {files, std::nullopt};
    }
    const std::string first = files.substr(0, space);
    const std::string second = files.substr(space + 1);
    std::cout << "  ▸ Two fastq files provided located at " << first << " and " << second
              << std::endl;
    return {Trim(first, kWhitespace), Trim(second, kWhitespace)};
}

std::vector<NodePath> FlattenCycles(const CycleMap& cycles) {
    std::vector<NodePath> all;
    for (const auto& [start_node, cycles_of_node] : cycles) {
        all.insert(all.end(), cycles_of_node.begin(), cycles_of_node.end());
    }
    return all;
}

size_t CountCycleNodes(const std::vector<NodePath>& cycles) {
    size_t count = 0;
    for (const NodePath& cycle : cycles) {
        count += cycle.size();
    }
    return count;
}

void PrintGraphAsDot(const std::string& graph_prefix) {
    SDBG sdbg;
    sdbg.LoadFromFile(graph_prefix.c_str());

    std::cout << "--------------DOT-FILE------------------" << std::endl;
    std::cout << "digraph TinyGraph {\n";
    for (uint64_t node = 0; node < sdbg.size(); ++node) {
        std::cout << "    " << node << ";\n";
    }
    for (uint64_t node = 0; node < sdbg.size(); ++node) {
        for (const uint64_t neighbor : NeighborList::Outgoing(sdbg, node)) {
            std::cout << "    " << node << " -> " << neighbor << ";\n";
        }
    }
    std::cout << "}\n";
    std::cout << "--------------DOT-FILE-END--------------" << std::endl;
}

RepeatRegion FindRepeatRegion(const SDBG& sdbg, const std::vector<NodePath>& cycles) {
    const NodeCounts counts = CountNodes(cycles);
    const int min_count =
        static_cast<int>(kMinRepeatShare * static_cast<double>(cycles.size()) + 0.5);
    RepeatRegion region;
    region.nodes = CollectRepeatNodes(cycles, counts, min_count);

    const NodeSet repeat_nodes(region.nodes.begin(), region.nodes.end());
    const NodePath& cycle = MostTypicalCycle(cycles, counts, repeat_nodes);
    const std::vector<RepeatStep> steps =
        WalkRepeat(cycle, [&](uint64_t node) { return repeat_nodes.count(node) != 0; });
    NodePath path;
    for (const RepeatStep& step : steps) {
        path.push_back(step.node);
    }
    region.sequence = NodePathToSequence(path, sdbg);
    return region;
}

CrisprSystem ReconstructSystem(const SDBG& sdbg, const std::vector<NodePath>& ordered_cycles) {
    const size_t right = RepeatExtension(sdbg, ordered_cycles, Direction::kForward);
    const size_t left = RepeatExtension(sdbg, ordered_cycles, Direction::kBackward);
    // The label of a node covers k bases. No repeat is left when the extensions are shorter.
    const size_t repeat_length = left + right > sdbg.k() ? left + right - sdbg.k() : 0;

    CrisprSystem system;
    std::vector<std::string> repeats;
    for (const NodePath& cycle : ordered_cycles) {
        std::string bases;
        for (size_t i = 0; i < cycle.size(); ++i) {
            bases +=
                NodePathToSequence({cycle[(cycle.size() - left + i) % cycle.size()]}, sdbg).back();
        }
        const size_t split = std::min(repeat_length, bases.size());
        repeats.push_back(bases.substr(0, split));
        system.spacers.push_back(bases.substr(split));
    }

    system.repeat = MostCommon(repeats);
    for (size_t i = 0; i < repeats.size(); ++i) {
        if (repeats[i] == system.repeat) system.sequence += repeats[i] + system.spacers[i];
    }
    // An array ends with a repeat. That one is often mutated, so the consensus stands in for it.
    system.sequence += system.repeat;
    return system;
}

}  // namespace mcaat
