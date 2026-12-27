#ifndef MCAAT_CAS_GENE_DETECTOR_H_
#define MCAAT_CAS_GENE_DETECTOR_H_

#include <cstdint>
#include <string>
#include <vector>

#include "sdbg/sdbg.h"

#include "cas/hmm_profile.h"
#include "graph/graph_types.h"

namespace mcaat {

/// A reading frame in the graph with its score against a profile.
struct AminoAcidPathInfo {
    std::string amino_acids;        ///< translated sequence
    NodePath node_path;             ///< nodes in reading direction
    std::string dna_sequence;       ///< bases from the start codon on
    double total_score = 0.0;       ///< bits
    double normalized_score = 0.0;  ///< bits per match state
    bool is_complete = false;       ///< ends at a stop codon, a dead end or the end of the profile
};

/// Follows the reading frames of one start codon through the graph and scores them.
class GeneDetector {
  public:
    /// Keeps references: the arguments must outlive the detector.
    GeneDetector(const SDBG& sdbg, const HmmProfile& profile) : sdbg_(sdbg), profile_(profile) {}

    /// Reading frames that start at the given base of the node, best score first.
    /// beam_width: number of paths that are kept after each base.
    std::vector<AminoAcidPathInfo> BeamSearchAminoAcids(uint64_t start_node, int beam_width,
                                                        int start_codon_offset) const;

  private:
    const SDBG& sdbg_;
    const HmmProfile& profile_;
};

}  // namespace mcaat

#endif  // MCAAT_CAS_GENE_DETECTOR_H_
