#ifndef MCAAT_CRISPR_ARRAYS_SPACER_SIMILARITY_H_
#define MCAAT_CRISPR_ARRAYS_SPACER_SIMILARITY_H_

#include <string>
#include <vector>

namespace mcaat {

/// 1 - edit distance / longer length, so equal sequences give 1. NaN when both are empty.
float StringSimilarity(const std::string& first, const std::string& second);

/// Total number of times the spacers occur in the sequence, without the first occurrence of each.
int CountDuplicateSpacers(const std::vector<std::string>& spacers,
                          const std::string& expected_sequence);

/// The first of the most similar choices. Empty when there are no choices.
std::string FindMostSimilarSequence(const std::string& sequence,
                                    const std::vector<std::string>& choices);

}  // namespace mcaat

#endif  // MCAAT_CRISPR_ARRAYS_SPACER_SIMILARITY_H_
