#ifndef MCAAT_CRISPR_ARRAYS_NODE_BITMAP_H_
#define MCAAT_CRISPR_ARRAYS_NODE_BITMAP_H_

#include <cstdint>
#include <vector>

namespace mcaat {

/// A set of graph nodes that needs one bit per node of the graph.
class NodeBitmap {
  public:
    /// An empty set for nodes below node_count.
    explicit NodeBitmap(uint64_t node_count) : words_(WordCount(node_count), 0) {}

    /// Size of the bitmap in 64-bit words.
    static uint64_t WordCount(uint64_t node_count) {
        return (node_count + kBitsPerWord - 1) / kBitsPerWord;
    }

    /// True when the node is in the set.
    bool Contains(uint64_t node) const {
        return (words_[node / kBitsPerWord] >> (node % kBitsPerWord)) & 1ULL;
    }

    /// Returns false when the node was already in the set.
    bool Insert(uint64_t node) {
        const uint64_t index = node / kBitsPerWord;
        uint64_t& word = words_[index];
        const uint64_t mask = 1ULL << (node % kBitsPerWord);
        if ((word & mask) != 0) return false;
        if (word == 0) used_words_.push_back(index);
        word |= mask;
        return true;
    }

    /// Resets only the words in use, so the cost does not depend on the graph size.
    void Clear() {
        for (const uint64_t index : used_words_) {
            words_[index] = 0;
        }
        used_words_.clear();
    }

  private:
    static constexpr uint64_t kBitsPerWord = 64;

    std::vector<uint64_t> words_;
    std::vector<uint64_t> used_words_;
};

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_NODE_BITMAP_H_
