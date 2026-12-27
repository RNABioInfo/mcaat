#include "cas/gene_detector.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <string_view>
#include <utility>

#include "cas/cas_types.h"
#include "graph/sequence_to_path.h"

namespace mcaat {

namespace {

/// Stop codon in a translated sequence.
constexpr char kStop = '*';

/// Shorter proteins are not reported, in amino acids.
constexpr size_t kMinProteinLength = 30;

/// Match states above and below the best one that a column computes.
constexpr int kBandWidth = 128;

/// A gene may have this many times more codons than the profile has match states.
constexpr double kMaxLengthRatio = 1.25;

/// Scores of all profile positions after the last amino acid of a path.
struct ViterbiColumn {
    std::vector<double> match;
    std::vector<double> insert;
    std::vector<double> remove;
    double best_score = kLowestScore;
    int best_position = 0;
    int protein_length = 0;
};

/// One path of the beam.
struct BeamState {
    uint64_t node;
    std::string dna;
    std::string amino_acids;
    ViterbiColumn column;
    NodePath path;
    bool reached_stop = false;
};

/// The paths after one more base.
struct BeamStep {
    std::vector<BeamState> open;
    std::vector<BeamState> finished;  ///< at a stop codon, a dead end or the end of the profile
};

/// Amino acid of a codon in the standard code, or 'X' if a base is unknown.
char TranslateCodon(std::string_view codon) {
    constexpr std::string_view kBases = "TCAG";
    constexpr std::string_view kCode =
        "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG";
    size_t index = 0;
    for (const char base : codon) {
        const size_t digit = kBases.find(base);
        if (digit == std::string_view::npos) return 'X';
        index = index * kBases.size() + digit;
    }
    return kCode[index];
}

ViterbiColumn MakeColumn(int length) {
    ViterbiColumn column;
    column.match.assign(length + 1, kLowestScore);
    column.insert.assign(length + 1, kLowestScore);
    column.remove.assign(length + 1, kLowestScore);
    return column;
}

double ScoreMatch(const HmmProfile& profile, const ViterbiColumn& previous, int position) {
    if (previous.protein_length == 0) return previous.match[0];
    const int before = position - 1;
    const auto transition = [&](ProfileTransition type) {
        return profile.TransitionScore(before, type);
    };
    return std::max({previous.match[before] + transition(ProfileTransition::kMatchToMatch),
                     previous.insert[before] + transition(ProfileTransition::kInsertToMatch),
                     previous.remove[before] + transition(ProfileTransition::kDeleteToMatch)});
}

double ScoreInsert(const HmmProfile& profile, const ViterbiColumn& previous, int position) {
    return std::max(previous.match[position] +
                        profile.TransitionScore(position, ProfileTransition::kMatchToInsert),
                    previous.insert[position] +
                        profile.TransitionScore(position, ProfileTransition::kInsertToInsert));
}

double ScoreDelete(const HmmProfile& profile, const ViterbiColumn& current, int position) {
    const int before = position - 1;
    return std::max(
        current.match[before] + profile.TransitionScore(before, ProfileTransition::kMatchToDelete),
        current.remove[before] +
            profile.TransitionScore(before, ProfileTransition::kDeleteToDelete));
}

/// The column after one more amino acid. Computes a band around the best position so far, and
/// all positions at the start of a protein, where the entry into the profile is still open.
ViterbiColumn ExtendColumn(const HmmProfile& profile, const ViterbiColumn& previous,
                           char amino_acid) {
    const int length = std::min(profile.Length(), static_cast<int>(profile.States().size()));
    if (length <= 0) return {};

    ViterbiColumn column = MakeColumn(length);
    column.protein_length = previous.protein_length + 1;
    column.best_position = previous.best_position;

    const bool is_banded = previous.protein_length >= kBandWidth;
    const int center = previous.best_position + 1;
    const int first = is_banded ? std::max(1, center - kBandWidth) : 1;
    const int last = is_banded ? std::min(length, center + kBandWidth) : length;
    for (int position = first; position <= last; ++position) {
        column.match[position] =
            ScoreMatch(profile, previous, position) + profile.MatchLogOdds(position, amino_acid);
        column.insert[position] =
            ScoreInsert(profile, previous, position) + profile.InsertLogOdds(position, amino_acid);
        if (column.match[position] > column.best_score) {
            column.best_score = column.match[position];
            column.best_position = position;
        }
    }
    for (int position = std::max(1, first - 1); position <= last; ++position) {
        column.remove[position] = ScoreDelete(profile, column, position);
    }
    return column;
}

BeamState MakeStartState(const SDBG& sdbg, const HmmProfile& profile, uint64_t start_node,
                         int start_codon_offset) {
    BeamState state;
    state.node = start_node;
    state.dna = NodePathToSequence({start_node}, sdbg).substr(start_codon_offset);
    state.path = {start_node};
    state.column = MakeColumn(profile.Length());
    state.column.match[0] = 0.0;
    for (size_t i = 0; i + kCodonLength <= state.dna.size(); i += kCodonLength) {
        const char amino_acid = TranslateCodon(std::string_view(state.dna).substr(i, kCodonLength));
        if (amino_acid == kStop) break;
        state.amino_acids += amino_acid;
        state.column = ExtendColumn(profile, state.column, amino_acid);
    }
    return state;
}

AminoAcidPathInfo MakeResult(const HmmProfile& profile, BeamState state, bool is_complete) {
    AminoAcidPathInfo result;
    result.amino_acids = std::move(state.amino_acids);
    result.node_path = std::move(state.path);
    result.dna_sequence = std::move(state.dna);
    result.total_score = HmmProfile::LogOddsToBits(state.column.best_score);
    result.normalized_score = result.total_score / profile.Length();
    result.is_complete = is_complete;
    return result;
}

/// The path with one more node, scored if the new base completes a codon.
BeamState ExtendPath(const SDBG& sdbg, const HmmProfile& profile, const BeamState& state,
                     uint64_t next_node) {
    BeamState next = state;
    next.node = next_node;
    next.dna += NodePathToSequence({next_node}, sdbg).back();
    next.path.push_back(next_node);
    if (next.dna.size() % kCodonLength != 0) return next;

    const char amino_acid =
        TranslateCodon(std::string_view(next.dna).substr(next.dna.size() - kCodonLength));
    next.reached_stop = amino_acid == kStop;
    if (next.reached_stop) return next;
    next.amino_acids += amino_acid;
    next.column = ExtendColumn(profile, next.column, amino_acid);
    return next;
}

/// Extends every path by all of its next bases. A gene is always read from its start codon
/// along the outgoing edges, on both sides of the array.
BeamStep ExtendBeam(const SDBG& sdbg, const HmmProfile& profile, std::vector<BeamState> beam,
                    size_t max_codons) {
    BeamStep step;
    for (BeamState& state : beam) {
        const NeighborList neighbors = NeighborList::Outgoing(sdbg, state.node);
        if (neighbors.empty() || state.column.best_position >= profile.Length()) {
            step.finished.push_back(std::move(state));
            continue;
        }
        if ((state.dna.size() + 1) / kCodonLength > max_codons) continue;
        for (const uint64_t neighbor : neighbors) {
            if (!sdbg.IsValidEdge(neighbor) || neighbor == state.node) continue;
            BeamState next = ExtendPath(sdbg, profile, state, neighbor);
            if (next.reached_stop) {
                step.finished.push_back(std::move(next));
            } else {
                step.open.push_back(std::move(next));
            }
        }
    }
    return step;
}

/// Keeps the paths with the best scores.
void PruneBeam(std::vector<BeamState>& beam, size_t beam_width) {
    if (beam.size() <= beam_width) return;
    std::partial_sort(beam.begin(), beam.begin() + beam_width, beam.end(),
                      [](const BeamState& a, const BeamState& b) {
                          return a.column.best_score > b.column.best_score;
                      });
    beam.resize(beam_width);
}

}  // namespace

std::vector<AminoAcidPathInfo> GeneDetector::BeamSearchAminoAcids(uint64_t start_node,
                                                                  int beam_width,
                                                                  int start_codon_offset) const {
    if (!sdbg_.IsValidEdge(start_node)) return {};

    std::vector<AminoAcidPathInfo> results;
    const auto add_results = [&](std::vector<BeamState> paths, bool is_complete) {
        for (BeamState& path : paths) {
            if (path.amino_acids.size() < kMinProteinLength) continue;
            results.push_back(MakeResult(profile_, std::move(path), is_complete));
        }
    };
    const size_t max_codons = static_cast<size_t>(std::ceil(profile_.Length() * kMaxLengthRatio));
    std::vector<BeamState> beam = {MakeStartState(sdbg_, profile_, start_node, start_codon_offset)};
    for (size_t depth = 0; depth < max_codons * kCodonLength && !beam.empty(); ++depth) {
        BeamStep step = ExtendBeam(sdbg_, profile_, std::move(beam), max_codons);
        add_results(std::move(step.finished), true);
        beam = std::move(step.open);
        PruneBeam(beam, static_cast<size_t>(beam_width));
    }
    add_results(std::move(beam), false);

    std::sort(results.begin(), results.end(),
              [](const AminoAcidPathInfo& a, const AminoAcidPathInfo& b) {
                  return a.total_score > b.total_score;
              });
    return results;
}

}  // namespace mcaat
