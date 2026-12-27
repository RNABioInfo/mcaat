#include "cas/start_codon_finder.h"

#include <algorithm>
#include <cstddef>
#include <queue>
#include <string>
#include <utility>

#include "graph/graph_neighbors.h"
#include "graph/sequence_to_path.h"

namespace mcaat {

namespace {

// Shortest reading frame of a candidate, in bp.
constexpr int kMinFirstOrfBp = 150;
constexpr int kMinNextOrfBp = 120;

/// A reading frame is followed for this distance, in bp.
constexpr int kOrfSearchBp = 300;

/// Stop codons are only recognised in this many bases, counted from the start codon.
constexpr size_t kOrfWindow = 100;

/// Slices of the distance range that share the candidates of a first gene.
constexpr int kDistanceBins = 50;

/// Nodes that the search for a first gene visits per wanted candidate.
constexpr int kNodesPerCandidate = 50;

bool IsStartCodon(const std::string& codon) {
    return codon == "ATG" || codon == "GTG" || codon == "TTG";
}

/// The codon is in reading order of the walk, so it is reversed on the way upstream.
bool IsStopCodon(std::string codon, SearchDirection direction) {
    if (direction == SearchDirection::kUpstream) std::reverse(codon.begin(), codon.end());
    return codon == "TAA" || codon == "TAG" || codon == "TGA";
}

/// Side of a node on which the search goes on.
Direction WalkDirection(SearchDirection direction) {
    return direction == SearchDirection::kDownstream ? Direction::kForward : Direction::kBackward;
}

/// Shares a number of candidates evenly between equal slices of a distance range.
///
/// Without it, the start codons of many co-assembled genomes near the array use up the
/// candidates, and the distances at which the genes lie are never searched.
class DistanceBins {
  public:
    DistanceBins(int min_distance, int max_distance, int max_candidates)
        : min_distance_(min_distance),
          range_(std::max(1, max_distance - min_distance)),
          capacity_(std::max(1, max_candidates / kDistanceBins)),
          counts_(kDistanceBins, 0) {}

    bool HasRoom(int distance) const { return counts_[BinOf(distance)] < capacity_; }
    bool AllFull() const { return full_bins_ == kDistanceBins; }

    void Add(int distance) {
        if (++counts_[BinOf(distance)] == capacity_) ++full_bins_;
    }

  private:
    int BinOf(int distance) const {
        return std::min(kDistanceBins - 1, (distance - min_distance_) * kDistanceBins / range_);
    }

    int min_distance_;
    int range_;
    int capacity_;
    std::vector<int> counts_;
    int full_bins_ = 0;
};

}  // namespace

std::vector<StartCodonCandidate> StartCodonFinder::FindStartCodonCandidates(
    uint64_t repeat_node, int min_distance, int max_distance, int max_candidates,
    SearchDirection direction) const {
    std::vector<StartCodonCandidate> candidates;
    if (max_candidates <= 0) return candidates;

    DistanceBins bins(min_distance, max_distance, max_candidates);
    int nodes_left = max_candidates * kNodesPerCandidate;
    const auto add_candidate = [&](uint64_t node, int node_distance) {
        const int offset = FindStartCodonOffset(node);
        const int distance = node_distance + offset;
        if (offset < 0 || distance < min_distance || distance > max_distance) return;
        if (!bins.HasRoom(distance)) return;
        if (EstimateOrfLength(node, offset, direction) < kMinFirstOrfBp) return;
        candidates.push_back({node, distance, offset});
        bins.Add(distance);
    };
    VisitByDistance(repeat_node, max_distance, direction, [&](uint64_t node, int node_distance) {
        add_candidate(node, node_distance);
        return !bins.AllFull() && --nodes_left > 0;
    });
    return candidates;
}

std::vector<StartCodonCandidate> StartCodonFinder::FindStartCodonCandidatesFromNode(
    uint64_t origin_node, int min_distance, int max_distance, int max_candidates,
    SearchDirection direction) const {
    std::vector<StartCodonCandidate> candidates;
    if (max_candidates <= 0) return candidates;

    const auto add_candidate = [&](uint64_t node, int node_distance) {
        if (node_distance < min_distance || node_distance > max_distance) return;
        const int offset = FindStartCodonOffset(node);
        if (offset < 0 || EstimateOrfLength(node, offset, direction) < kMinNextOrfBp) return;
        candidates.push_back({node, node_distance + offset, offset});
    };
    VisitByDistance(origin_node, max_distance, direction, [&](uint64_t node, int node_distance) {
        add_candidate(node, node_distance);
        return static_cast<int>(candidates.size()) < max_candidates;
    });
    return candidates;
}

int StartCodonFinder::FindStartCodonOffset(uint64_t node) const {
    const std::string sequence = NodePathToSequence({node}, sdbg_);
    for (size_t i = 0; i + kCodonLength <= sequence.size(); ++i) {
        if (IsStartCodon(sequence.substr(i, kCodonLength))) return static_cast<int>(i);
    }
    return -1;
}

/// Visits nodes in order of their distance from the origin until visit returns false.
template <typename Visit>
void StartCodonFinder::VisitByDistance(uint64_t origin, int max_distance, SearchDirection direction,
                                       Visit visit) const {
    std::set<uint64_t> visited{origin};
    std::queue<std::pair<uint64_t, int>> queue;
    queue.push({origin, 0});
    while (!queue.empty()) {
        const auto [node, distance] = queue.front();
        queue.pop();
        if (!visit(node, distance)) return;
        if (distance >= max_distance) continue;
        for (const uint64_t neighbor : FindNeighbors(sdbg_, node, WalkDirection(direction))) {
            if (!CanEnter(neighbor, visited)) continue;
            queue.push({neighbor, distance + 1});
            visited.insert(neighbor);
        }
    }
}

bool StartCodonFinder::CanEnter(uint64_t node, const std::set<uint64_t>& visited) const {
    return sdbg_.IsValidEdge(node) && visited.count(node) == 0 &&
           (blocked_nodes_.empty() || !blocked_nodes_[node]);
}

std::optional<uint64_t> StartCodonFinder::FindNextNode(uint64_t node, SearchDirection direction,
                                                       const std::set<uint64_t>& visited) const {
    for (const uint64_t neighbor : FindNeighbors(sdbg_, node, WalkDirection(direction))) {
        if (CanEnter(neighbor, visited)) return neighbor;
    }
    return std::nullopt;
}

/// Distance in bp from the start codon to the first stop codon in its frame, along one path.
/// Stop codons are only recognised in the first kOrfWindow bases; behind that the walk only
/// measures how far the path continues, up to kOrfSearchBp.
int StartCodonFinder::EstimateOrfLength(uint64_t node, int start_offset,
                                        SearchDirection direction) const {
    const bool downstream = direction == SearchDirection::kDownstream;
    std::string walked = NodePathToSequence({node}, sdbg_);
    if (downstream) {
        walked.erase(0, start_offset);
    } else {
        walked.resize(start_offset);
        std::reverse(walked.begin(), walked.end());
    }
    for (size_t i = 0; i + kCodonLength <= walked.size(); i += kCodonLength) {
        if (IsStopCodon(walked.substr(i, kCodonLength), direction)) return static_cast<int>(i);
    }

    int length = static_cast<int>(walked.size());
    std::set<uint64_t> visited{node};
    while (length < kOrfSearchBp) {
        const std::optional<uint64_t> next = FindNextNode(node, direction, visited);
        if (!next) break;
        node = *next;
        visited.insert(node);
        const std::string sequence = NodePathToSequence({node}, sdbg_);
        walked += downstream ? sequence.back() : sequence.front();
        ++length;
        if (walked.size() % kCodonLength == 0 &&
            IsStopCodon(walked.substr(walked.size() - kCodonLength), direction)) {
            break;
        }
        if (walked.size() > kOrfWindow) walked.erase(0, walked.size() - kOrfWindow);
    }
    return length;
}

}  // namespace mcaat
