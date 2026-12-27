#ifndef MCAAT_CAS_HMM_PROFILE_H_
#define MCAAT_CAS_HMM_PROFILE_H_

#include <string>
#include <vector>

namespace mcaat {

/// Moves between the states of a profile, in the order of a HMMER3 transition line.
enum class ProfileTransition {
    kMatchToMatch,    ///< match -> match
    kMatchToInsert,   ///< match -> insert
    kMatchToDelete,   ///< match -> delete
    kInsertToMatch,   ///< insert -> match
    kInsertToInsert,  ///< insert -> insert
    kDeleteToMatch,   ///< delete -> match
    kDeleteToDelete   ///< delete -> delete
};

/// Log probabilities of one match state and the insert state behind it.
struct ProfileState {
    std::vector<double> match_emissions;   ///< one per amino acid
    std::vector<double> insert_emissions;  ///< one per amino acid
    std::vector<double> transitions;       ///< indexed by ProfileTransition
};

/// A HMMER3 protein profile. Positions of match states start at 1.
class HmmProfile {
  public:
    /// Reads the first profile of a HMMER3 text file. Returns false if it has no states.
    bool LoadFromFile(const std::string& filename);

    /// Number of match states according to the header.
    int Length() const { return length_; }

    /// The match states. Element 0 is position 1.
    const std::vector<ProfileState>& States() const { return states_; }

    /// Log odds of the amino acid in a match state against the background.
    double MatchLogOdds(int position, char amino_acid) const;

    /// Log odds of the amino acid in an insert state against the background.
    double InsertLogOdds(int position, char amino_acid) const;

    /// Log probability of leaving the state at this position by the given move.
    double TransitionScore(int position, ProfileTransition transition) const;

    /// Index of the amino acid in the emission vectors, or -1.
    static int AminoAcidToIndex(char amino_acid);

    /// Converts a natural log odds score to bits.
    static double LogOddsToBits(double log_odds);

  private:
    void ParseHeader(const std::string& line);
    bool HasState(int position) const;

    int length_ = 0;
    std::vector<ProfileState> states_;
    std::vector<double> match_background_;
    std::vector<double> insert_background_;
};

}  // namespace mcaat

#endif  // MCAAT_CAS_HMM_PROFILE_H_
