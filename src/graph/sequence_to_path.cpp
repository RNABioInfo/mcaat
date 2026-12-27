#include "graph/sequence_to_path.h"

#include <algorithm>
#include <cstdint>
#include <iterator>
#include <string_view>
#include <vector>

namespace mcaat {

namespace {

constexpr uint8_t kInvalidBase = 0;

/// Base in the alphabet of the graph (A=1, C=2, G=3, T=4), or kInvalidBase.
uint8_t EncodeBase(char base) {
    switch (base) {
        case 'A':
        case 'a':
            return 1;
        case 'C':
        case 'c':
            return 2;
        case 'G':
        case 'g':
            return 3;
        case 'T':
        case 't':
            return 4;
        default:
            return kInvalidBase;
    }
}

/// Inverse of EncodeBase(), with N for every other code.
char DecodeBase(uint8_t code) {
    constexpr std::string_view kBases = "NACGT";
    return code < kBases.size() ? kBases[code] : 'N';
}

}  // namespace

NodePath SequenceToNodePath(const std::string& seq, const SDBG& sdbg) {
    const size_t k = sdbg.k();
    if (seq.size() < k) return {};

    std::vector<uint8_t> encoded(seq.size());
    std::transform(seq.begin(), seq.end(), encoded.begin(), EncodeBase);

    NodePath path;
    path.reserve(seq.size() - k + 1);
    for (size_t i = 0; i + k <= encoded.size(); ++i) {
        const uint8_t* k_mer = encoded.data() + i;
        if (std::find(k_mer, k_mer + k, kInvalidBase) != k_mer + k) continue;

        const uint64_t node = sdbg.IndexBinarySearch(k_mer);
        if (node != SDBG::kNullID && sdbg.IsValidEdge(node)) path.push_back(node);
    }
    return path;
}

std::string NodePathToSequence(const NodePath& path, const SDBG& sdbg) {
    std::string sequence;
    std::vector<uint8_t> label(sdbg.k());
    for (const uint64_t node : path) {
        sdbg.GetLabel(node, label.data());
        const auto first_new_base = sequence.empty() ? label.begin() : label.end() - 1;
        std::transform(first_new_base, label.end(), std::back_inserter(sequence), DecodeBase);
    }
    return sequence;
}

}  // namespace mcaat
