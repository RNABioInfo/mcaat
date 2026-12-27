#include "crispr_arrays/spacer_similarity.h"

#include <algorithm>

#include "config/text.h"

namespace mcaat {

namespace {

/// Overlapping occurrences count separately.
int CountOccurrences(const std::string& text, const std::string& pattern) {
    int count = 0;
    for (size_t position = text.find(pattern); position != std::string::npos;
         position = text.find(pattern, position + 1)) {
        ++count;
    }
    return count;
}

}  // namespace

float StringSimilarity(const std::string& first, const std::string& second) {
    const float distance = static_cast<float>(EditDistance(first, second));
    return 1.0 - distance / static_cast<float>(std::max(first.size(), second.size()));
}

int CountDuplicateSpacers(const std::vector<std::string>& spacers,
                          const std::string& expected_sequence) {
    int duplicates = 0;
    for (const std::string& spacer : spacers) {
        duplicates += std::max(0, CountOccurrences(expected_sequence, spacer) - 1);
    }
    return duplicates;
}

std::string FindMostSimilarSequence(const std::string& sequence,
                                    const std::vector<std::string>& choices) {
    std::string most_similar;
    float best_similarity = -1.0;
    for (const std::string& choice : choices) {
        const float similarity = StringSimilarity(sequence, choice);
        if (similarity > best_similarity) {
            best_similarity = similarity;
            most_similar = choice;
        }
    }
    return most_similar;
}

}  // namespace mcaat
