#include "crispr_arrays/sequence_ops.h"

#include <algorithm>
#include <array>
#include <numeric>
#include <sstream>

#include "spoa/spoa.hpp"

#include "config/text.h"

namespace mcaat {

namespace {

constexpr size_t kMaxTailLength = 40;
constexpr size_t kMinTailLength = 5;
constexpr double kMinTailAgreement = 0.6;
/// The tail ends after this many weak positions in a row.
constexpr int kMaxWeakPositions = 3;
constexpr int kMaxTailEdits = 2;

constexpr int kSpoaMatch = 5;
constexpr int kSpoaMismatch = -4;
constexpr int kSpoaGapOpen = -8;
constexpr int kSpoaGapExtend = -6;

/// Longest end of `left` that is also a start of `right`.
size_t OverlapLength(const std::string& left, const std::string& right) {
    size_t length = std::min(left.size(), right.size());
    while (left.compare(left.size() - length, length, right, 0, length) != 0) {
        --length;
    }
    return length;
}

/// Share of the most frequent base at a position counted from the end.
/// Returns 0 when no spacer has a known base there.
double BaseAgreement(const std::vector<std::string>& spacers, size_t position_from_end) {
    constexpr std::array<char, 4> kBases = {'A', 'C', 'G', 'T'};
    std::array<int, kBases.size()> counts{};
    for (const std::string& spacer : spacers) {
        const char base = spacer[spacer.size() - 1 - position_from_end];
        for (size_t i = 0; i < counts.size(); ++i) {
            if (base == kBases[i]) ++counts[i];
        }
    }
    const int total = std::accumulate(counts.begin(), counts.end(), 0);
    if (total == 0) return 0;
    return static_cast<double>(*std::max_element(counts.begin(), counts.end())) / total;
}

}  // namespace

std::unordered_set<std::string> DistinctKmers(const std::string& sequence, size_t k) {
    std::unordered_set<std::string> kmers;
    for (size_t i = 0; i + k <= sequence.size(); ++i) {
        kmers.insert(sequence.substr(i, k));
    }
    return kmers;
}

std::string GlueKmers(const std::string& line) {
    std::istringstream words(line);
    std::string sequence;
    std::string kmer;
    while (words >> kmer) {
        sequence += kmer.substr(OverlapLength(sequence, kmer));
    }
    return sequence;
}

std::string SpoaConsensus(const std::vector<std::string>& sequences) {
    if (sequences.empty()) return "";
    if (sequences.size() == 1) return sequences.front();

    const auto engine = spoa::AlignmentEngine::Create(spoa::AlignmentType::kNW, kSpoaMatch,
                                                      kSpoaMismatch, kSpoaGapOpen, kSpoaGapExtend);
    spoa::Graph graph;
    for (const std::string& sequence : sequences) {
        graph.AddAlignment(engine->Align(sequence, graph), sequence);
    }
    return graph.GenerateConsensus();
}

size_t DetectTailLength(const std::vector<std::string>& spacers) {
    if (spacers.size() < 2) return 0;
    const auto shortest = std::min_element(
        spacers.begin(), spacers.end(),
        [](const std::string& a, const std::string& b) { return a.size() < b.size(); });
    if (shortest->size() < kMinSpacerAfterTrim + kMinTailLength) return 0;
    const size_t max_length = std::min(kMaxTailLength, shortest->size() - kMinSpacerAfterTrim);

    size_t tail_length = 0;
    int weak_positions = 0;
    for (size_t i = 0; i < max_length && weak_positions < kMaxWeakPositions; ++i) {
        const double agreement = BaseAgreement(spacers, i);
        if (agreement == 0) break;
        if (agreement >= kMinTailAgreement) {
            weak_positions = 0;
            tail_length = i + 1;
        } else {
            ++weak_positions;
        }
    }
    return tail_length >= kMinTailLength ? tail_length : 0;
}

bool TailMatchesFront(const std::string& tail, const std::string& front) {
    if (tail.empty() || front.empty()) return false;
    const size_t length = std::min(tail.size(), front.size());
    return EditDistance(tail.substr(tail.size() - length), front.substr(0, length)) <=
           kMaxTailEdits;
}

double Median(std::vector<int> values) {
    if (values.empty()) return 0;
    std::sort(values.begin(), values.end());
    const size_t middle = values.size() / 2;
    if (values.size() % 2 == 1) return values[middle];
    return (values[middle - 1] + values[middle]) / 2.0;
}

std::string RotateToMostFrequentKmer(const std::string& sequence, const KmerCounts& counts,
                                     size_t k) {
    size_t best_position = 0;
    int best_count = 0;
    for (size_t i = 0; i + k <= sequence.size(); ++i) {
        const auto found = counts.find(sequence.substr(i, k));
        if (found != counts.end() && found->second > best_count) {
            best_count = found->second;
            best_position = i;
        }
    }
    return sequence.substr(best_position) + sequence.substr(0, best_position);
}

}  // namespace mcaat
