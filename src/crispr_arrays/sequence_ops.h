#ifndef MCAAT_CRISPR_ARRAYS_SEQUENCE_OPS_H_
#define MCAAT_CRISPR_ARRAYS_SEQUENCE_OPS_H_

#include <cstddef>
#include <string>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace mcaat {

/// K-mer -> number of occurrences.
using KmerCounts = std::unordered_map<std::string, int>;

/// Spacers are never trimmed below this length.
constexpr size_t kMinSpacerAfterTrim = 15;

/// All distinct k-mers of the sequence. Empty when it is shorter than k.
std::unordered_set<std::string> DistinctKmers(const std::string& sequence, size_t k);

/// Joins space-separated k-mers into one sequence by their longest overlap.
std::string GlueKmers(const std::string& line);

/// Partial-order consensus of the sequences.
std::string SpoaConsensus(const std::vector<std::string>& sequences);

/// Length of the repeat part left at the end of the spacers, found by majority vote.
/// Returns 0 when there is none.
size_t DetectTailLength(const std::vector<std::string>& spacers);

/// True when the tail equals the start of the repeat front within 2 edits.
/// The tail belongs to the next repeat, so it must look like the repeat.
bool TailMatchesFront(const std::string& tail, const std::string& front);

/// Returns 0 for an empty list.
double Median(std::vector<int> values);

/// Rotates a circular sequence so that it starts with its most frequent k-mer.
std::string RotateToMostFrequentKmer(const std::string& sequence, const KmerCounts& counts,
                                     size_t k);

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_SEQUENCE_OPS_H_
