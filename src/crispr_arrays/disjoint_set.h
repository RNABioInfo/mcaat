#ifndef MCAAT_CRISPR_ARRAYS_DISJOINT_SET_H_
#define MCAAT_CRISPR_ARRAYS_DISJOINT_SET_H_

#include <numeric>
#include <vector>

namespace mcaat {

/// Union-find over the integers 0..size-1.
class DisjointSet {
  public:
    /// Every element starts in a set of its own.
    explicit DisjointSet(int size) : parent_(size) { std::iota(parent_.begin(), parent_.end(), 0); }

    /// Representative of the set that contains the element.
    int Find(int element) {
        if (parent_[element] != element) parent_[element] = Find(parent_[element]);
        return parent_[element];
    }

    /// Returns false when both elements were already in the same set.
    bool Unite(int first, int second) {
        const int first_root = Find(first);
        const int second_root = Find(second);
        if (first_root == second_root) return false;
        parent_[first_root] = second_root;
        return true;
    }

  private:
    std::vector<int> parent_;
};

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_DISJOINT_SET_H_
