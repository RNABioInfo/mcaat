#ifndef MCAAT_CRISPR_ARRAY_SEQUENCE_OPS_H_
#define MCAAT_CRISPR_ARRAY_SEQUENCE_OPS_H_

#include <string>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

/// Pure sequence functions used to turn graph cycles into repeats and spacers.
namespace sequence_ops {

/// All distinct k-mers of seq; empty when seq is shorter than k.
std::unordered_set<std::string> get_kmers(const std::string& seq, int k);

/// Join a space-separated k-mer walk into one sequence by longest overlap.
std::string glue_kmers(const std::string& line);

/// Levenshtein distance, or max_dist + 1 as soon as it exceeds max_dist.
int edit_distance(const std::string& a, const std::string& b, int max_dist);

/// Reverse complement; characters outside ACGTN map to '\0'.
std::string revcomp(const std::string& s);

/// min(seq, revcomp(seq)), so both strands share one key.
std::string canonical_seq(const std::string& s);

/// Partial-order consensus of weighted sequences.
std::string spoa_consensus(const std::vector<std::pair<std::string, int>>& seq_weights);

/// Length of the repeat part left at the end of the spacers, found by majority vote.
int detect_tail_length(const std::vector<std::string>& spacers);

/// True when the tail matches a prefix of the front consensus within 2 edits.
/// The tail is the start of the next repeat, so it must look like the repeat.
bool validate_tail_matches_front(const std::string& tail, const std::string& front);

/// Median; sorts vals. Returns 0 for an empty vector.
double median(std::vector<int>& vals);

/// Rotate s to start at its most frequent k-mer according to freq_map.
std::string freq_rotation(const std::string& s,
                          const std::unordered_map<std::string, int>& freq_map,
                          int kmer_size);

/// True when seq repeats a unit of at most half its length with < 15% mismatch.
bool is_tandem_repeat(const std::string& seq);

/// Spacers shorter than this are never trimmed further.
constexpr int MIN_SPACER_AFTER_TRIM = 15;

}  // namespace sequence_ops

#endif  // MCAAT_CRISPR_ARRAY_SEQUENCE_OPS_H_
