#include "crispr_arrays/cycle_search.h"

#include <algorithm>
#include <utility>

#include "crispr_arrays/coverage_filter.h"

namespace mcaat {

namespace {

/// Bounds the time spent in one tangled region.
constexpr int kMaxSteps = 10000000;

}  // namespace

bool CycleSearch::Result::DependsOnAny(const phmap::flat_hash_set<uint64_t>& nodes) const {
    if (nodes.size() < visited.size()) {
        return std::any_of(nodes.begin(), nodes.end(),
                           [&](uint64_t node) { return visited.count(node) != 0; });
    }
    return std::any_of(visited.begin(), visited.end(),
                       [&](const auto& entry) { return nodes.count(entry.first) != 0; });
}

CycleSearch::CycleSearch(const SDBG& sdbg, const Settings::CycleFinderSettings& settings,
                         const NodeBitmap& excluded)
    : sdbg_(sdbg),
      excluded_(excluded),
      max_length_(settings.cycle_max_length),
      min_length_(static_cast<size_t>(settings.cycle_min_length)) {}

CycleSearch::Result CycleSearch::Run(uint64_t start_node) {
    Reset(start_node);
    // An excluded start node cannot be its own successor, so no cycle can close.
    if (excluded_.Contains(start_node)) return {};

    Enter(start_node);
    for (int step = 0; step < kMaxSteps && !levels_.empty(); ++step) {
        const Step outcome = EnterNextCandidate();
        if (outcome == Step::kTooManyCycles) {
            result_.cycles.clear();
            break;
        }
        if (outcome == Step::kExhausted) Leave();
    }
    RecordUnfinishedLevels();
    return std::move(result_);
}

void CycleSearch::Reset(uint64_t start_node) {
    start_node_ = start_node;
    start_multiplicity_ = sdbg_.EdgeMultiplicity(start_node);
    path_.clear();
    levels_.clear();
    result_ = {};
}

void CycleSearch::Enter(uint64_t node) {
    path_.push_back(node);
    LimitOf(node) = static_cast<int>(path_.size());
    levels_.push_back({SelectUsable(node, NeighborList::Outgoing(sdbg_, node)), max_length_});
}

/// Reports the current path for every visit at which the start node is a candidate. The start
/// node stays a candidate, so a path can be reported once per visit.
CycleSearch::Step CycleSearch::EnterNextCandidate() {
    Level& level = levels_.back();
    for (int i = 0; i < level.candidates.size(); ++i) {
        const uint64_t candidate = level.candidates[i];
        if (candidate == start_node_) {
            level.way_back = 1;
            if (path_.size() <= min_length_) continue;
            result_.cycles.push_back(path_);
            if (result_.cycles.size() >= kMaxCyclesPerStartNode) return Step::kTooManyCycles;
        } else if (static_cast<int>(path_.size()) < LimitOf(candidate)) {
            level.candidates.Remove(i);
            Enter(candidate);
            return Step::kEntered;
        }
    }
    return Step::kExhausted;
}

void CycleSearch::Leave() {
    const uint64_t node = path_.back();
    const int way_back = levels_.back().way_back;
    path_.pop_back();
    levels_.pop_back();

    if (!levels_.empty()) levels_.back().way_back = std::min(levels_.back().way_back, way_back);
    if (way_back < max_length_) RaiseLimits(node, way_back);
}

/// `node` reaches the start node in `way_back` steps. Allows longer paths into it and into the
/// nodes before it, as long as the whole cycle keeps the maximum length.
void CycleSearch::RaiseLimits(uint64_t node, int way_back) {
    const phmap::flat_hash_set<uint64_t> on_path(path_.begin(), path_.end());
    std::vector<std::pair<uint64_t, int>> pending = {{node, way_back}};
    while (!pending.empty()) {
        const auto [current, distance] = pending.back();
        pending.pop_back();

        const int new_limit = max_length_ - distance + 1;
        int& limit = LimitOf(current);
        if (limit >= new_limit) continue;
        limit = new_limit;
        for (const uint64_t previous :
             SelectUsable(current, NeighborList::Incoming(sdbg_, current))) {
            if (on_path.count(previous) == 0) pending.emplace_back(previous, distance + 1);
        }
    }
}

int& CycleSearch::LimitOf(uint64_t node) {
    return result_.visited.try_emplace(node, max_length_).first->second;
}

NeighborList CycleSearch::SelectUsable(uint64_t node, const NeighborList& neighbors) const {
    NeighborList usable;
    for (const uint64_t neighbor : neighbors) {
        if (neighbor != node && !excluded_.Contains(neighbor) &&
            !IsTooRare(start_multiplicity_, sdbg_.EdgeMultiplicity(neighbor))) {
            usable.Append(neighbor);
        }
    }
    return usable;
}

/// A search that stops early has read candidates that it never entered.
void CycleSearch::RecordUnfinishedLevels() {
    for (const Level& level : levels_) {
        for (const uint64_t candidate : level.candidates) {
            LimitOf(candidate);
        }
    }
}

}  // namespace mcaat
