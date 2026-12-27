#ifndef MCAAT_CRISPR_ARRAYS_SPACER_SIMILARITY_H_
#define MCAAT_CRISPR_ARRAYS_SPACER_SIMILARITY_H_

#include <string>
#include <vector>

namespace mcaat {

/// 1 for equal sequences, 0 when every base differs: 1 - edit distance / longer length. NaN when
/// both are empty.
float StringSimilarity(const std::string& first, const std::string& second);

/// How often spacers occur in the sequence beyond their first occurrence, summed up.
int CountDuplicateSpacers(const std::vector<std::string>& spacers,
                          const std::string& expected_sequence);

/// The first of the most similar choices. Empty when there are no choices.
std::string FindMostSimilarSequence(const std::string& sequence,
                                    const std::vector<std::string>& choices);

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_SPACER_SIMILARITY_H_
