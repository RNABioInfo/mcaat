#ifndef MCAAT_CAS_GENE_SCORER_H_
#define MCAAT_CAS_GENE_SCORER_H_

#include <cstddef>
#include <cstdint>
#include <vector>

#include "sdbg/sdbg.h"

#include "cas/cas_types.h"
#include "cas/gene_detector.h"
#include "cas/profile_library.h"

namespace mcaat {

/// Scores the gene that starts at a graph node against HMM profiles.
class GeneScorer {
  public:
    /// Keeps references: the arguments must outlive the scorer.
    GeneScorer(const SDBG& sdbg, const ProfileLibrary& library, const CasWorkflowOptions& options)
        : sdbg_(sdbg), library_(library), options_(options) {}

    /// Best complete gene within the length limits of the profile. Without one, the result is
    /// incomplete and has the lowest score. distance_from_repeat is only copied to the result.
    DetectedCasGene ScoreStartNodeWithProfile(uint64_t start_node, int distance_from_repeat,
                                              int start_codon_offset, size_t profile_index,
                                              SearchDirection direction) const;

    /// Best normalized score of any reading frame, also of one with a wrong length. Not below 0.
    double ScoreForPrefilter(uint64_t start_node, int start_codon_offset,
                             size_t profile_index) const;

  private:
    std::vector<AminoAcidPathInfo> FindReadingFrames(uint64_t start_node, int start_codon_offset,
                                                     size_t profile_index) const;
    DetectedCasGene ScoreGene(uint64_t start_node, int start_codon_offset,
                              size_t profile_index) const;

    const SDBG& sdbg_;
    const ProfileLibrary& library_;
    const CasWorkflowOptions& options_;
};

}  // namespace mcaat

#endif  // MCAAT_CAS_GENE_SCORER_H_
