#include "crispr_arrays/crispr_region.h"

#include <algorithm>
#include <iterator>
#include <unordered_map>
#include <utility>

namespace mcaat {

namespace {

/// Tarjan's algorithm. Uses an explicit stack, because paths in the graph can be longer than
/// the call stack allows.
class ComponentSearch {
  public:
    explicit ComponentSearch(const SDBG& sdbg) : sdbg_(sdbg) {}

    std::vector<NodePath> Run() {
        for (uint64_t node = 0; node < sdbg_.size(); ++node) {
            if (sdbg_.IsValidEdge(node) && states_.count(node) == 0) SearchFrom(node);
        }
        return std::move(components_);
    }

  private:
    struct NodeState {
        int index;     ///< order of discovery
        int lowest;    ///< lowest index reachable from the node
        bool is_open;  ///< not assigned to a component yet
    };
    struct Frame {
        uint64_t node;
        NeighborList neighbors;
        int next_neighbor;
    };

    void SearchFrom(uint64_t root) {
        Enter(root);
        while (!frames_.empty()) {
            Frame& frame = frames_.back();
            if (frame.next_neighbor == frame.neighbors.size()) {
                Leave();
                continue;
            }
            const uint64_t neighbor = frame.neighbors[frame.next_neighbor++];
            const auto found = states_.find(neighbor);
            if (found == states_.end()) {
                Enter(neighbor);
            } else if (found->second.is_open) {
                LowerTo(frame.node, found->second.index);
            }
        }
    }

    void Enter(uint64_t node) {
        const int index = static_cast<int>(states_.size());
        states_[node] = {index, index, true};
        open_nodes_.push_back(node);
        frames_.push_back({node, NeighborList::Outgoing(sdbg_, node), 0});
    }

    void Leave() {
        const uint64_t node = frames_.back().node;
        frames_.pop_back();
        const NodeState state = states_[node];
        if (state.lowest == state.index) CloseComponent(node);
        if (!frames_.empty()) LowerTo(frames_.back().node, state.lowest);
    }

    void LowerTo(uint64_t node, int index) {
        int& lowest = states_[node].lowest;
        lowest = std::min(lowest, index);
    }

    void CloseComponent(uint64_t root) {
        NodePath component;
        do {
            component.push_back(open_nodes_.back());
            open_nodes_.pop_back();
            states_[component.back()].is_open = false;
        } while (component.back() != root);
        if (component.size() > 1) components_.push_back(std::move(component));
    }

    const SDBG& sdbg_;
    std::unordered_map<uint64_t, NodeState> states_;
    NodePath open_nodes_;
    std::vector<Frame> frames_;
    std::vector<NodePath> components_;
};

/// All nodes at most `margin` steps before or after a node of a cycle.
NodeSet CollectSurroundings(const SDBG& sdbg, const std::vector<NodePath>& cycles, size_t margin) {
    NodeSet collected;
    for (const NodePath& cycle : cycles) {
        collected.insert(cycle.begin(), cycle.end());
    }

    NodePath frontier(collected.begin(), collected.end());
    for (size_t step = 0; step < margin && !frontier.empty(); ++step) {
        NodePath next_frontier;
        for (const uint64_t node : frontier) {
            for (const NeighborList& neighbors :
                 {NeighborList::Incoming(sdbg, node), NeighborList::Outgoing(sdbg, node)}) {
                std::copy_if(neighbors.begin(), neighbors.end(), std::back_inserter(next_frontier),
                             [&](uint64_t neighbor) { return collected.insert(neighbor).second; });
            }
        }
        frontier = std::move(next_frontier);
    }
    return collected;
}

/// The region with the nodes of a component and the edges between them.
CrisprRegion MakeRegion(const SDBG& sdbg, const NodePath& component) {
    CrisprRegion region;
    region.nodes.insert(component.begin(), component.end());
    for (const uint64_t node : component) {
        for (const uint64_t neighbor : NeighborList::Outgoing(sdbg, node)) {
            if (region.Contains(neighbor)) ++region.edge_count;
        }
    }
    return region;
}

}  // namespace

std::vector<NodePath> FindStronglyConnectedComponents(const SDBG& sdbg) {
    return ComponentSearch(sdbg).Run();
}

std::vector<CrisprRegion> ExtractCrisprRegions(SDBG& sdbg, const std::vector<NodePath>& cycles,
                                               size_t margin) {
    const NodeSet kept_nodes = CollectSurroundings(sdbg, cycles, margin);
    for (uint64_t node = 0; node < sdbg.size(); ++node) {
        if (sdbg.IsValidEdge(node) && kept_nodes.count(node) == 0) sdbg.SetInvalidEdge(node);
    }

    std::vector<CrisprRegion> regions;
    for (const NodePath& component : FindStronglyConnectedComponents(sdbg)) {
        regions.push_back(MakeRegion(sdbg, component));
    }
    return regions;
}

std::vector<NodePath> SelectReads(const CrisprRegion& region, const std::vector<NodePath>& reads) {
    std::vector<NodePath> selected;
    std::copy_if(reads.begin(), reads.end(), std::back_inserter(selected),
                 [&](const NodePath& read) {
                     return region.Contains(read.at(0)) || region.Contains(read.back());
                 });
    return selected;
}

std::vector<NodePath> SelectCycles(const CrisprRegion& region,
                                   const std::vector<NodePath>& cycles) {
    std::vector<NodePath> selected;
    std::copy_if(cycles.begin(), cycles.end(), std::back_inserter(selected),
                 [&](const NodePath& cycle) {
                     return std::all_of(cycle.begin(), cycle.end(),
                                        [&](uint64_t node) { return region.Contains(node); });
                 });
    return selected;
}

}  // namespace mcaat
