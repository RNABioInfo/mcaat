#include "protospacers/phage_curator.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iterator>
#include <map>
#include <utility>

#include "graph/sequence_to_path.h"

namespace mcaat {

namespace {

/// Excerpts up to this length are dropped. They say too little about the phage.
constexpr size_t kMaxRejectedBases = 500;
/// At most this many path combinations are tried, those with the highest mean multiplicity first.
constexpr size_t kMaxCandidates = 50;

// Coverage may drop to a tenth or grow fivefold along a phage.
constexpr double kMinRelativeMultiplicity = 0.1;
constexpr double kMaxRelativeMultiplicity = 5.0;

/// Maximum relative to the minimum when the ratios give an empty range.
constexpr double kFallbackRelativeMultiplicity = 50.0;

/// A path with the mean multiplicity of the nodes after its start node.
struct BeamPath {
    NodePath nodes;
    double mean_multiplicity;

    int StepCount() const { return static_cast<int>(nodes.size()) - 1; }

    void Append(uint64_t node, double multiplicity) {
        const int steps = StepCount();
        mean_multiplicity =
            (mean_multiplicity * steps + multiplicity) / static_cast<double>(steps + 1);
        nodes.push_back(node);
    }
};

/// Best-first search that keeps a limited number of open paths.
class BeamSearch {
  public:
    BeamSearch(const SDBG& sdbg, Direction direction, const std::set<uint64_t>& forbidden,
               const BeamSearchOptions& options)
        : sdbg_(sdbg), direction_(direction), forbidden_(forbidden), options_(options) {}

    std::vector<NodePath> FindPathsFrom(uint64_t start) {
        std::vector<NodePath> finished;
        const double start_multiplicity = sdbg_.EdgeMultiplicity(start);
        if (!options_.multiplicity.Contains(start_multiplicity)) return finished;

        AddOpenPath({{start}, start_multiplicity});
        while (!open_paths_.empty()) {
            BeamPath path = std::move(open_paths_.extract(open_paths_.begin()).mapped());
            if (path.StepCount() >= options_.min_steps && path.StepCount() <= options_.max_steps) {
                finished.push_back(std::move(path.nodes));
            } else {
                Branch(path);
            }
        }
        return finished;
    }

  private:
    /// Rank and number of a path. Of two paths with the same rank the newer one comes first.
    using Priority = std::pair<double, size_t>;

    void AddOpenPath(BeamPath path) {
        const double rank =
            path.mean_multiplicity * std::sqrt(static_cast<double>(path.nodes.size()));
        open_paths_.emplace(Priority{rank, path_count_++}, std::move(path));
        if (options_.beam_width > 0 &&
            open_paths_.size() > static_cast<size_t>(options_.beam_width)) {
            open_paths_.erase(std::prev(open_paths_.end()));
        }
    }

    void Branch(const BeamPath& path) {
        for (const uint64_t neighbor : FindNeighbors(sdbg_, path.nodes.back(), direction_)) {
            if (!CanAppend(path, neighbor)) continue;
            BeamPath branch = path;
            branch.Append(neighbor, sdbg_.EdgeMultiplicity(neighbor));
            AddOpenPath(FollowSimplePath(std::move(branch)));
        }
    }

    BeamPath FollowSimplePath(BeamPath path) const {
        while (path.StepCount() < options_.max_steps) {
            const uint64_t next = FindSimplePathNeighbor(sdbg_, path.nodes.back(), direction_);
            if (next == SDBG::kNullID || !CanAppend(path, next)) break;
            path.Append(next, sdbg_.EdgeMultiplicity(next));
        }
        return path;
    }

    bool CanAppend(const BeamPath& path, uint64_t node) const {
        return std::find(path.nodes.begin(), path.nodes.end(), node) == path.nodes.end() &&
               forbidden_.count(node) == 0 &&
               options_.multiplicity.Contains(sdbg_.EdgeMultiplicity(node));
    }

    const SDBG& sdbg_;
    const Direction direction_;
    const std::set<uint64_t>& forbidden_;
    const BeamSearchOptions options_;
    std::map<Priority, BeamPath, std::greater<Priority>> open_paths_;
    size_t path_count_ = 0;
};

/// Joins the paths that start at both ends of a spacer. Both begin with a node of the spacer.
NodePath JoinFlanks(const NodePath& backward, const NodePath& spacer, const NodePath& forward) {
    NodePath joined;
    joined.reserve(backward.size() + spacer.size() + forward.size());
    joined.insert(joined.end(), backward.rbegin(), backward.rend() - 1);
    joined.insert(joined.end(), spacer.begin(), spacer.end());
    joined.insert(joined.end(), forward.begin() + 1, forward.end());
    return joined;
}

/// Opens a file for appending and reports a failure to stderr.
std::ofstream OpenForAppending(const std::string& filename) {
    std::ofstream out(filename, std::ios::app);
    if (!out) std::cerr << "Error opening file: " << filename << "\n";
    return out;
}

}  // namespace

PhageCurator::PhageCurator(SDBG& sdbg, const GroupedPaths& grouped_paths,
                           const RepeatToSpacers& repeat_to_spacers)
    : sdbg_(sdbg), grouped_paths_(grouped_paths) {
    for (uint64_t node = 0; node < sdbg.size(); ++node) {
        sdbg.SetValidEdge(node);
    }
    std::cout << "Revalidated all graph nodes." << std::endl;

    for (const auto& [repeat_node, spacers] : repeat_to_spacers) {
        for (const NodePath& spacer : spacers) {
            spacer_nodes_.insert(spacer.begin(), spacer.end());
        }
    }
}

std::vector<NodePath> PhageCurator::FindBeamPaths(uint64_t start, Direction direction,
                                                  const std::set<uint64_t>& forbidden,
                                                  const BeamSearchOptions& options) const {
    return BeamSearch(sdbg_, direction, forbidden, options).FindPathsFrom(start);
}

void PhageCurator::WriteContiguousExcerpts(int max_total_bp, const std::string& filename) const {
    std::ofstream out = OpenForAppending(filename);
    if (!out) return;

    int excerpt_count = 0;
    for (const auto& [group, spacers] : grouped_paths_) {
        excerpt_count += WriteExcerpts(out, spacers, [&](const NodePath& spacer) {
            return FindContiguousExcerpt(spacer, max_total_bp);
        });
    }
    std::cout << "\nSaved " << excerpt_count << " contiguous paths in " << filename << std::endl;
}

void PhageCurator::WriteQualityExcerpts(int max_length, const std::string& filename,
                                        int beam_width) const {
    std::ofstream out = OpenForAppending(filename);
    if (!out) return;

    int excerpt_count = 0;
    size_t group_count = 0;
    size_t spacer_count = 0;
    size_t path_count = 0;
    for (const auto& [group, spacers] : grouped_paths_) {
        std::cout << "Processed groups: " << ++group_count << "\r";
        excerpt_count += WriteExcerpts(out, spacers, [&](const NodePath& spacer) {
            return FindQualityExcerpt(spacer, max_length, beam_width);
        });
        spacer_count += spacers.size();
        for (const auto& [first_node, paths] : spacers) {
            path_count += paths.size();
        }
        std::cout << "Processed counts:" << group_count << "," << spacer_count << "," << path_count
                  << ";";
    }
    std::cout << "\nSaved " << excerpt_count << " quality paths in " << filename << std::endl;
}

/// Writes the excerpt of each spacer path that has one. Returns their number.
int PhageCurator::WriteExcerpts(std::ostream& out, const SpacerToPaths& spacers,
                                const ExcerptFinder& find_excerpt) const {
    int excerpt_count = 0;
    for (const auto& [first_node, paths] : spacers) {
        for (const NodePath& spacer : paths) {
            const NodePath excerpt = spacer.empty() ? NodePath{} : find_excerpt(spacer);
            if (excerpt.empty()) continue;
            out << ">phage_excerpt_" << NodePathToSequence(spacer, sdbg_) << "\n"
                << NodePathToSequence(excerpt, sdbg_) << "\n";
            ++excerpt_count;
        }
    }
    return excerpt_count;
}

/// The spacer with its greedy extensions; empty when one side is missing or it is too short.
NodePath PhageCurator::FindContiguousExcerpt(const NodePath& spacer, int max_total_bp) const {
    const int available_steps = max_total_bp - static_cast<int>(CountBases(spacer.size()));
    if (available_steps <= 0) return {};

    const int backward_steps = available_steps / 2;
    const NodePath backward =
        ExtendGreedily(spacer.front(), spacer, Direction::kBackward, backward_steps);
    // Steps that the backward side could not use go to the forward side.
    const int forward_steps = available_steps - (static_cast<int>(backward.size()) - 1);
    const NodePath forward =
        ExtendGreedily(spacer.back(), spacer, Direction::kForward, forward_steps);
    if (backward.size() == 1 || forward.size() == 1) return {};

    NodePath excerpt = JoinFlanks(backward, spacer, forward);
    if (CountBases(excerpt.size()) <= kMaxRejectedBases) return {};
    return excerpt;
}

/// The spacer with the best pair of beam search paths; empty when there is none.
NodePath PhageCurator::FindQualityExcerpt(const NodePath& spacer, int max_length,
                                          int beam_width) const {
    const int available_steps = max_length - static_cast<int>(spacer.size());
    if (available_steps <= 0) return {};

    const int backward_steps = available_steps / 2;
    const std::vector<NodePath> backward_paths =
        FindBeamPaths(spacer.front(), Direction::kBackward, spacer_nodes_,
                      {1, backward_steps, beam_width, AcceptedMultiplicities(spacer.front())});
    const std::vector<NodePath> forward_paths = FindBeamPaths(
        spacer.back(), Direction::kForward, spacer_nodes_,
        {1, available_steps - backward_steps, beam_width, AcceptedMultiplicities(spacer.back())});

    struct Candidate {
        const NodePath* backward;
        const NodePath* forward;
        double mean_multiplicity;
    };
    std::vector<Candidate> candidates;
    candidates.reserve(backward_paths.size() * forward_paths.size());
    for (const NodePath& backward : backward_paths) {
        for (const NodePath& forward : forward_paths) {
            candidates.push_back(
                {&backward, &forward, MeanMultiplicity(JoinFlanks(backward, spacer, forward))});
        }
    }
    std::sort(candidates.begin(), candidates.end(), [](const Candidate& a, const Candidate& b) {
        return a.mean_multiplicity > b.mean_multiplicity;
    });
    if (candidates.size() > kMaxCandidates) candidates.resize(kMaxCandidates);

    for (const Candidate& candidate : candidates) {
        NodePath excerpt = JoinFlanks(*candidate.backward, spacer, *candidate.forward);
        if (CountBases(excerpt.size()) > kMaxRejectedBases) return excerpt;
    }
    return {};
}

/// Path from start that takes the most abundant node in each step. It avoids all spacers.
NodePath PhageCurator::ExtendGreedily(uint64_t start, const NodePath& spacer, Direction direction,
                                      int max_steps) const {
    const MultiplicityRange accepted = AcceptedMultiplicities(start);
    std::set<uint64_t> visited(spacer.begin(), spacer.end());
    NodePath path{start};
    for (int step = 0; step < max_steps; ++step) {
        const uint64_t next = FindBestExtension(path.back(), direction, visited, accepted);
        if (next == SDBG::kNullID) break;
        path.push_back(next);
        visited.insert(next);
    }
    return path;
}

/// The next node of an unbranched path, else the most abundant neighbor, else SDBG::kNullID.
uint64_t PhageCurator::FindBestExtension(uint64_t node, Direction direction,
                                         const std::set<uint64_t>& visited,
                                         const MultiplicityRange& accepted) const {
    const auto is_accepted = [&](uint64_t candidate) {
        return visited.count(candidate) == 0 && spacer_nodes_.count(candidate) == 0 &&
               accepted.Contains(sdbg_.EdgeMultiplicity(candidate));
    };
    const uint64_t simple = FindSimplePathNeighbor(sdbg_, node, direction);
    if (simple != SDBG::kNullID && is_accepted(simple)) return simple;

    uint64_t best = SDBG::kNullID;
    double best_multiplicity = 0.0;
    for (const uint64_t neighbor : FindNeighbors(sdbg_, node, direction)) {
        const double multiplicity = sdbg_.EdgeMultiplicity(neighbor);
        if (is_accepted(neighbor) && multiplicity > best_multiplicity) {
            best = neighbor;
            best_multiplicity = multiplicity;
        }
    }
    return best;
}

/// Multiplicities that a node of the same phage may have.
MultiplicityRange PhageCurator::AcceptedMultiplicities(uint64_t node) const {
    const double multiplicity = sdbg_.EdgeMultiplicity(node);
    const double min = std::max(1.0, kMinRelativeMultiplicity * multiplicity);
    const double max = kMaxRelativeMultiplicity * multiplicity;
    return {min, max < min ? min * kFallbackRelativeMultiplicity : max};
}

/// Mean over the nodes of the path, which must not be empty.
double PhageCurator::MeanMultiplicity(const NodePath& path) const {
    double sum = 0.0;
    for (const uint64_t node : path) {
        sum += sdbg_.EdgeMultiplicity(node);
    }
    return sum / static_cast<double>(path.size());
}

}  // namespace mcaat
