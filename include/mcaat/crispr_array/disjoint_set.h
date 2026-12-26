#ifndef MCAAT_CRISPR_ARRAY_DISJOINT_SET_H_
#define MCAAT_CRISPR_ARRAY_DISJOINT_SET_H_

#include <numeric>
#include <vector>

/// Union-find over the integers 0..size-1.
class DisjointSet {
public:
    explicit DisjointSet(int size) : parent_(size) {
        std::iota(parent_.begin(), parent_.end(), 0);
    }

    int find(int x) {
        if (parent_[x] != x) parent_[x] = find(parent_[x]);
        return parent_[x];
    }

    void unite(int x, int y) {
        const int px = find(x), py = find(y);
        if (px != py) parent_[px] = py;
    }

private:
    std::vector<int> parent_;
};

#endif  // MCAAT_CRISPR_ARRAY_DISJOINT_SET_H_
