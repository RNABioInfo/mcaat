#ifndef MCAAT_GRAPH_GRAPH_TYPES_H_
#define MCAAT_GRAPH_GRAPH_TYPES_H_

#include <array>
#include <cstdint>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "sdbg/sdbg.h"

namespace mcaat {

/// Length of the k-mers of the graph. Loaded graphs state their own in SDBG::k().
constexpr unsigned kKmerSize = 23;

/// Nodes in walking order. A node is the id of an edge in the succinct de Bruijn graph.
using NodePath = std::vector<uint64_t>;

/// Nodes without an order.
using NodeSet = std::unordered_set<uint64_t>;

/// Node -> how often it occurs.
using NodeCounts = std::unordered_map<uint64_t, int>;

/// Start node -> cycles through that node.
using CycleMap = std::unordered_map<uint64_t, std::vector<NodePath>>;

/// A de Bruijn graph node has at most one neighbor per base.
constexpr int kMaxNeighbors = 4;

/// The neighbors of one node in one direction. Works in range-based for loops.
class NeighborList {
  public:
    /// The successors of a node; empty for an invalid node.
    static NeighborList Outgoing(const SDBG& sdbg, uint64_t node) {
        NeighborList list;
        list.SetCount(sdbg.OutgoingEdges(node, list.nodes_.data()));
        return list;
    }

    /// The predecessors of a node; empty for an invalid node.
    static NeighborList Incoming(const SDBG& sdbg, uint64_t node) {
        NeighborList list;
        list.SetCount(sdbg.IncomingEdges(node, list.nodes_.data()));
        return list;
    }

    /// Holds at most kMaxNeighbors nodes.
    void Append(uint64_t node) { nodes_[count_++] = node; }

    /// Moves the last node to the free place, so the order changes.
    void Remove(int index) { nodes_[index] = nodes_[--count_]; }

    /// First node.
    const uint64_t* begin() const { return nodes_.data(); }

    /// Behind the last node.
    const uint64_t* end() const { return nodes_.data() + count_; }

    /// Node at the index, which must be below size().
    uint64_t operator[](int index) const { return nodes_[index]; }

    /// Number of neighbors.
    int size() const { return count_; }

    /// True when there is no neighbor.
    bool empty() const { return count_ == 0; }

  private:
    /// SDBG returns -1 for an invalid node.
    void SetCount(int count) { count_ = count > 0 ? count : 0; }

    std::array<uint64_t, kMaxNeighbors> nodes_{};
    int count_ = 0;
};

}  // namespace mcaat

#endif  // MCAAT_GRAPH_GRAPH_TYPES_H_
