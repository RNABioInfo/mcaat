#include "cas/gene_scorer.h"

#include <algorithm>
#include <map>
#include <tuple>

namespace mcaat {

namespace {

/// Start node, profile index, offset of the start codon, side of the array.
using ScoreKey = std::tuple<uint64_t, size_t, int, SearchDirection>;

}  // namespace

DetectedCasGene GeneScorer::ScoreStartNodeWithProfile(uint64_t start_node, int distance_from_repeat,
                                                      int start_codon_offset, size_t profile_index,
                                                      SearchDirection direction) const {
    // The search windows overlap and the family refinement scores the same start again. One
    // cache per thread needs no lock, and the parallel loops rarely share a profile.
    thread_local std::map<ScoreKey, DetectedCasGene> cache;

    const ScoreKey key{start_node, profile_index, start_codon_offset, direction};
    const auto cached = cache.find(key);
    DetectedCasGene gene;
    if (cached != cache.end()) {
        gene = cached->second;
    } else {
        gene = ScoreGene(start_node, start_codon_offset, profile_index);
        if (library_.Profile(profile_index) != nullptr) cache[key] = gene;
    }
    gene.distance_from_repeat = distance_from_repeat;
    return gene;
}

double GeneScorer::ScoreForPrefilter(uint64_t start_node, int start_codon_offset,
                                     size_t profile_index) const {
    double best_score = 0.0;
    for (const AminoAcidPathInfo& path :
         FindReadingFrames(start_node, start_codon_offset, profile_index)) {
        best_score = std::max(best_score, path.normalized_score);
    }
    return best_score;
}

/// Reading frames of the gene, best score first. Has none if the profile could not be read.
std::vector<AminoAcidPathInfo> GeneScorer::FindReadingFrames(uint64_t start_node,
                                                             int start_codon_offset,
                                                             size_t profile_index) const {
    const HmmProfile* profile = library_.Profile(profile_index);
    if (profile == nullptr) return {};
    return GeneDetector(sdbg_, *profile)
        .BeamSearchAminoAcids(start_node, options_.beam_width, start_codon_offset);
}

DetectedCasGene GeneScorer::ScoreGene(uint64_t start_node, int start_codon_offset,
                                      size_t profile_index) const {
    const ProfileSize& size = library_.Sizes()[profile_index];
    DetectedCasGene gene;
    gene.start_node = start_node;
    gene.profile_index = profile_index;
    for (const AminoAcidPathInfo& path :
         FindReadingFrames(start_node, start_codon_offset, profile_index)) {
        const int length = static_cast<int>(path.dna_sequence.size());
        if (!path.is_complete || length < size.min_bp || length > size.max_bp) continue;
        if (path.normalized_score <= gene.normalized_score) continue;
        gene.normalized_score = path.normalized_score;
        gene.gene_length = length;
        gene.node_path = path.node_path;
        gene.is_complete = true;
        gene.amino_acids = path.amino_acids;
    }
    return gene;
}

}  // namespace mcaat
