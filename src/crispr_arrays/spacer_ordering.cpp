#include "crispr_arrays/spacer_ordering.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <limits>
#include <optional>
#include <unordered_map>
#include <unordered_set>
#include <utility>

#include "crispr_arrays/cycle_cover.h"
#include "crispr_arrays/disjoint_set.h"

namespace mcaat {

namespace {

/// Stands for the part of the genome before and after the array.
constexpr uint32_t kOutsideCycles = std::numeric_limits<uint32_t>::max();

/// Cycle index -> value.
using CycleScores = std::unordered_map<uint32_t, int>;

/// Node -> the only cycle that contains it.
using UniqueNodes = std::unordered_map<uint64_t, uint32_t>;

/// Cycle `before` comes earlier in the array than cycle `after`.
struct Constraint {
    uint32_t before;
    uint32_t after;

    bool IsBetweenCycles() const { return before != kOutsideCycles && after != kOutsideCycles; }
    bool operator==(const Constraint& other) const {
        return before == other.before && after == other.after;
    }
    bool operator>(const Constraint& other) const {
        return std::pair(before, after) > std::pair(other.before, other.after);
    }
};

struct ConstraintHash {
    size_t operator()(const Constraint& constraint) const {
        const std::hash<uint32_t> hash;
        return hash(constraint.before) ^ (hash(constraint.after) << 1);
    }
};

using ConstraintSet = std::unordered_set<Constraint, ConstraintHash>;

/// Constraint -> number of times it was observed.
using ConstraintCounts = std::unordered_map<Constraint, int, ConstraintHash>;

UniqueNodes FindUniqueNodes(const std::vector<NodePath>& cycles) {
    const NodeCounts cycles_per_node = CountCyclesPerNode(cycles);
    UniqueNodes unique_nodes;
    for (uint32_t i = 0; i < cycles.size(); ++i) {
        for (const uint64_t node : NodeSet(cycles[i].begin(), cycles[i].end())) {
            if (cycles_per_node.at(node) == 1) unique_nodes[node] = i;
        }
    }
    return unique_nodes;
}

/// The cycles that have a node of their own.
std::vector<uint32_t> ListPlaceableCycles(const UniqueNodes& unique_nodes) {
    std::vector<uint32_t> cycles;
    std::unordered_set<uint32_t> seen;
    for (const auto& [node, cycle] : unique_nodes) {
        if (seen.insert(cycle).second) cycles.push_back(cycle);
    }
    return cycles;
}

/// The only cycle that contains the node. kOutsideCycles when there is no such cycle.
uint32_t CycleOf(uint64_t node, const UniqueNodes& unique_nodes) {
    const auto found = unique_nodes.find(node);
    return found == unique_nodes.end() ? kOutsideCycles : found->second;
}

/// All pairs of cycles in the read. Benchmarks gave worse orders with neighboring cycles only.
std::vector<Constraint> ListCyclePairs(const NodePath& read, const UniqueNodes& unique_nodes) {
    std::vector<uint32_t> visited;
    for (const uint64_t node : read) {
        const uint32_t cycle = CycleOf(node, unique_nodes);
        if (cycle != kOutsideCycles) visited.push_back(cycle);
    }
    std::vector<Constraint> pairs;
    for (size_t i = 0; i < visited.size(); ++i) {
        for (size_t j = i + 1; j < visited.size(); ++j) {
            if (visited[i] != visited[j]) pairs.push_back({visited[i], visited[j]});
        }
    }
    return pairs;
}

/// The first change of cycle in a read that starts and ends inside cycles.
std::optional<Constraint> FindFirstTransition(const NodePath& read,
                                              const UniqueNodes& unique_nodes) {
    const uint32_t first = CycleOf(read.at(0), unique_nodes);
    if (first == kOutsideCycles || CycleOf(read.back(), unique_nodes) == kOutsideCycles) {
        return std::nullopt;
    }
    for (const uint64_t node : read) {
        const uint32_t cycle = CycleOf(node, unique_nodes);
        if (cycle != first) return Constraint{first, cycle};
    }
    return std::nullopt;
}

/// The constraints of all reads, in the order of the reads.
std::vector<Constraint> DeriveConstraints(const std::vector<NodePath>& reads,
                                          const UniqueNodes& unique_nodes) {
    std::vector<Constraint> constraints;
    for (const NodePath& read : reads) {
        const std::vector<Constraint> pairs = ListCyclePairs(read, unique_nodes);
        constraints.insert(constraints.end(), pairs.begin(), pairs.end());
        const std::optional<Constraint> transition = FindFirstTransition(read, unique_nodes);
        if (transition) constraints.push_back(*transition);
    }
    return constraints;
}

/// Maximum spanning forest of the constraints, weighted by how often they were observed.
ConstraintSet SelectSpanningForest(const std::vector<Constraint>& constraints) {
    ConstraintCounts counts;
    std::unordered_map<uint32_t, int> set_ids;
    for (const Constraint& constraint : constraints) {
        ++counts[constraint];
        set_ids.try_emplace(constraint.before, static_cast<int>(set_ids.size()));
        set_ids.try_emplace(constraint.after, static_cast<int>(set_ids.size()));
    }

    std::vector<std::pair<int, Constraint>> by_count;
    for (const auto& [constraint, count] : counts) {
        by_count.emplace_back(count, constraint);
    }
    std::sort(by_count.begin(), by_count.end(), [](const auto& left, const auto& right) {
        return left.first != right.first ? left.first > right.first : left.second > right.second;
    });

    ConstraintSet forest;
    DisjointSet connected(static_cast<int>(set_ids.size()));
    for (const auto& [count, constraint] : by_count) {
        if (connected.Unite(set_ids.at(constraint.before), set_ids.at(constraint.after))) {
            forest.insert(constraint);
        }
    }
    return forest;
}

/// Constraints without contradictions, and the scores of the cycles after the removal.
struct ConsistentConstraints {
    std::vector<Constraint> constraints;
    CycleScores scores;
};

/// Removes constraints between cycles that are not in the spanning forest. Each removed constraint
/// lowers the score of the cycle it points to.
ConsistentConstraints RemoveContradictions(const std::vector<Constraint>& constraints,
                                           CycleScores scores) {
    const ConstraintSet forest = SelectSpanningForest(constraints);
    std::vector<Constraint> kept;
    for (const Constraint& constraint : constraints) {
        if (constraint.IsBetweenCycles() && forest.count(constraint) == 0) {
            --scores[constraint.after];
        } else {
            kept.push_back(constraint);
        }
    }
    return {std::move(kept), std::move(scores)};
}

/// Topological sort that prefers the cycle with the highest score when several are possible.
class CycleSorter {
  public:
    CycleSorter(const std::vector<uint32_t>& cycles, const std::vector<Constraint>& constraints,
                CycleScores scores)
        : scores_(std::move(scores)) {
        for (const uint32_t cycle : cycles) {
            start_affinity_[cycle] = 0;
        }
        for (const Constraint& constraint : constraints) {
            if (constraint.IsBetweenCycles()) {
                ++open_constraints_[constraint];
            } else if (constraint.before == kOutsideCycles) {
                ++start_affinity_[constraint.after];
            } else {
                --start_affinity_[constraint.before];
            }
        }
        std::copy_if(cycles.begin(), cycles.end(), std::back_inserter(candidates_),
                     [&](uint32_t cycle) { return !HasPredecessor(cycle); });
    }

    /// Fills the indices and the sort confidence of the result.
    CycleOrder Run() {
        CycleOrder order;
        while (!candidates_.empty()) {
            const uint32_t cycle = TakeBestCandidate();
            order.cycle_indices.push_back(cycle);
            ReleaseSuccessors(cycle);
        }
        order.sort_confidence = confidence_sum_ / order.cycle_indices.size();
        return order;
    }

  private:
    bool HasPredecessor(uint32_t cycle) const {
        return std::any_of(open_constraints_.begin(), open_constraints_.end(),
                           [&](const auto& entry) { return entry.first.after == cycle; });
    }

    /// Removes the candidate with the highest score and adds its share of all scores to the
    /// confidence sum.
    uint32_t TakeBestCandidate() {
        auto best = candidates_.begin();
        float best_score = std::numeric_limits<float>::lowest();
        float score_sum = 0.0;
        for (auto candidate = candidates_.begin(); candidate != candidates_.end(); ++candidate) {
            const float score = static_cast<float>(start_affinity_.at(*candidate)) +
                                static_cast<float>(scores_.at(*candidate));
            if (score >= best_score) {
                best_score = score;
                best = candidate;
            }
            score_sum += std::abs(score);
        }
        confidence_sum_ += std::abs(best_score) / score_sum;

        const uint32_t cycle = *best;
        candidates_.erase(best);
        return cycle;
    }

    /// Removes the constraints of a placed cycle. Cycles without another predecessor become
    /// candidates.
    void ReleaseSuccessors(uint32_t placed_cycle) {
        std::vector<uint32_t> successors;
        for (auto entry = open_constraints_.begin(); entry != open_constraints_.end();) {
            if (entry->first.before != placed_cycle) {
                ++entry;
                continue;
            }
            successors.push_back(entry->first.after);
            scores_[entry->first.after] += entry->second;
            entry = open_constraints_.erase(entry);
        }
        for (const uint32_t successor : successors) {
            if (!HasPredecessor(successor)) candidates_.push_back(successor);
        }
    }

    CycleScores scores_;
    CycleScores start_affinity_;  ///< high: near the start of the array, low: near the end
    ConstraintCounts open_constraints_;
    std::vector<uint32_t> candidates_;
    float confidence_sum_ = 0.0;
};

}  // namespace

CycleOrder OrderCycles(const std::vector<NodePath>& reads, const std::vector<NodePath>& cycles) {
    const UniqueNodes unique_nodes = FindUniqueNodes(cycles);
    const std::vector<uint32_t> placeable_cycles = ListPlaceableCycles(unique_nodes);
    CycleScores scores;
    for (const uint32_t cycle : placeable_cycles) {
        scores[cycle] = 0;
    }

    const std::vector<Constraint> constraints = DeriveConstraints(reads, unique_nodes);
    std::cout << "      ▸ " << constraints.size() << " constraints derived" << std::endl;
    ConsistentConstraints kept = RemoveContradictions(constraints, std::move(scores));
    const float constraint_confidence =
        static_cast<float>(kept.constraints.size()) / static_cast<float>(constraints.size());
    std::cout << "      ▸ " << kept.constraints.size()
              << " constraints remain after resolving cycles (confidence = " << std::fixed
              << std::setprecision(2) << constraint_confidence * 100 << "%)" << std::endl;

    CycleOrder order =
        CycleSorter(placeable_cycles, kept.constraints, std::move(kept.scores)).Run();
    order.constraint_confidence = constraint_confidence;
    return order;
}

std::vector<NodePath> ArrangeCycles(const std::vector<uint32_t>& cycle_indices,
                                    const std::vector<NodePath>& cycles) {
    std::vector<NodePath> arranged;
    for (const uint32_t index : cycle_indices) {
        if (index < cycles.size()) arranged.push_back(cycles[index]);
    }
    return arranged;
}

}  // namespace mcaat
