#include "protospacers/protospacer_finder.h"

#include <algorithm>
#include <cstddef>
#include <utility>

namespace mcaat {

namespace {

/// The entry and the exit node of a path do not belong to the protospacer.
constexpr size_t kOuterNodesPerPath = 2;

/// Finds all paths that lead from an entry node through one spacer to an exit node.
class SpacerPathSearch {
  public:
    /// The first nodes of all spacers are the keys of all_spacers.
    SpacerPathSearch(const SDBG& sdbg, const SpacerNodeSets& all_spacers,
                     const std::set<uint64_t>& spacer_nodes, const std::set<uint64_t>& exits,
                     int min_steps)
        : sdbg_(sdbg),
          all_spacers_(all_spacers),
          spacer_nodes_(spacer_nodes),
          exits_(exits),
          min_steps_(min_steps) {}

    std::vector<NodePath> FindPathsFrom(const std::set<uint64_t>& entries) {
        for (const uint64_t entry : entries) {
            Visit(entry);
        }
        return std::move(found_paths_);
    }

  private:
    void Visit(uint64_t node) {
        const int steps = static_cast<int>(path_.size());
        if (steps > static_cast<int>(spacer_nodes_.size())) return;

        path_.push_back(node);
        if (exits_.count(node) > 0 && steps >= min_steps_) {
            found_paths_.push_back(path_);
        } else {
            for (const uint64_t neighbor : NeighborList::Outgoing(sdbg_, node)) {
                if (CanEnter(neighbor)) Visit(neighbor);
            }
        }
        path_.pop_back();
    }

    bool CanEnter(uint64_t node) const {
        if (std::find(path_.begin(), path_.end(), node) != path_.end()) return false;
        if (spacer_nodes_.count(node) > 0) return true;
        // An exit may not lead into another spacer.
        return exits_.count(node) > 0 && all_spacers_.count(node) == 0;
    }

    const SDBG& sdbg_;
    const SpacerNodeSets& all_spacers_;
    const std::set<uint64_t>& spacer_nodes_;
    const std::set<uint64_t>& exits_;
    const int min_steps_;
    NodePath path_;
    std::vector<NodePath> found_paths_;
};

/// Removes every path that is part of a longer one. The result is sorted, longest path first.
std::vector<NodePath> RemoveSubpaths(std::vector<NodePath> paths) {
    std::sort(paths.begin(), paths.end(),
              [](const NodePath& a, const NodePath& b) { return a.size() > b.size(); });
    std::vector<NodePath> kept;
    for (NodePath& path : paths) {
        const bool is_subpath =
            std::any_of(kept.begin(), kept.end(), [&path](const NodePath& longer) {
                return longer.size() > path.size() &&
                       std::search(longer.begin(), longer.end(), path.begin(), path.end()) !=
                           longer.end();
            });
        if (!is_subpath) kept.push_back(std::move(path));
    }
    return kept;
}

/// Keeps each path that shares no node with a path kept before it.
std::vector<NodePath> SelectDisjointPaths(const std::vector<NodePath>& paths) {
    std::vector<NodePath> disjoint;
    std::set<uint64_t> used_nodes;
    for (const NodePath& path : paths) {
        const bool overlaps = std::any_of(
            path.begin(), path.end(), [&](uint64_t node) { return used_nodes.count(node) > 0; });
        if (overlaps) continue;
        used_nodes.insert(path.begin(), path.end());
        disjoint.push_back(path);
    }
    return disjoint;
}

}  // namespace

ProtospacerFinder::ProtospacerFinder(const SDBG& sdbg, const RepeatToSpacers& repeat_to_spacers)
    : sdbg_(sdbg) {
    for (const auto& [repeat_node, spacers] : repeat_to_spacers) {
        for (const NodePath& spacer : spacers) {
            if (spacer.empty()) continue;
            spacer_nodes_[spacer.front()] = std::set<uint64_t>(spacer.begin(), spacer.end());
            spacer_to_repeat_[spacer.front()] = repeat_node;
        }
    }
    boundaries_ = FindBoundaries();
}

GroupedPaths ProtospacerFinder::FindProtospacerPaths(const SpacerNodeSets& entries,
                                                     const SpacerNodeSets& exits,
                                                     int min_steps) const {
    // The spacers are visited in ascending order, so a path belongs to the smallest one.
    std::map<NodePath, uint64_t> path_to_spacer;
    for (const auto& [first_node, spacer_entries] : entries) {
        const auto spacer_exits = exits.find(first_node);
        const auto spacer = spacer_nodes_.find(first_node);
        if (spacer_exits == exits.end() || spacer == spacer_nodes_.end()) continue;

        SpacerPathSearch search(sdbg_, spacer_nodes_, spacer->second, spacer_exits->second,
                                min_steps);
        for (const NodePath& path :
             SelectDisjointPaths(RemoveSubpaths(search.FindPathsFrom(spacer_entries)))) {
            if (path.size() <= kOuterNodesPerPath) continue;
            path_to_spacer.emplace(NodePath(path.begin() + 1, path.end() - 1), first_node);
        }
    }
    return GroupPaths(path_to_spacer);
}

/// Neighbors on one side of the spacer, without its own nodes and first nodes of other spacers.
std::set<uint64_t> ProtospacerFinder::FindOuterNodes(const std::set<uint64_t>& spacer_nodes,
                                                     Direction direction) const {
    std::set<uint64_t> outer_nodes;
    for (const uint64_t node : spacer_nodes) {
        for (const uint64_t neighbor : FindNeighbors(sdbg_, node, direction)) {
            if (spacer_nodes.count(neighbor) == 0 && spacer_nodes_.count(neighbor) == 0) {
                outer_nodes.insert(neighbor);
            }
        }
    }
    return outer_nodes;
}

SpacerBoundaries ProtospacerFinder::FindBoundaries() const {
    SpacerBoundaries boundaries;
    for (const auto& [first_node, spacer_nodes] : spacer_nodes_) {
        std::set<uint64_t> entries = FindOuterNodes(spacer_nodes, Direction::kBackward);
        std::set<uint64_t> exits = FindOuterNodes(spacer_nodes, Direction::kForward);
        if (entries.empty() || exits.empty()) continue;
        boundaries.entries[first_node] = std::move(entries);
        boundaries.exits[first_node] = std::move(exits);
    }
    return boundaries;
}

/// Removes the paths that are part of another one and sorts the rest by repeat and spacer.
GroupedPaths ProtospacerFinder::GroupPaths(
    const std::map<NodePath, uint64_t>& path_to_spacer) const {
    std::vector<NodePath> paths;
    for (const auto& [path, spacer] : path_to_spacer) {
        paths.push_back(path);
    }
    paths = RemoveSubpaths(std::move(paths));
    std::sort(paths.begin(), paths.end());

    GroupedPaths grouped_paths;
    for (const NodePath& path : paths) {
        const uint64_t spacer = path_to_spacer.at(path);
        grouped_paths[spacer_to_repeat_.at(spacer)][spacer].push_back(path);
    }
    return grouped_paths;
}

}  // namespace mcaat
