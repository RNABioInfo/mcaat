#include "cas/hmm_profile.h"

#include <cctype>
#include <cmath>
#include <cstddef>
#include <fstream>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string_view>

#include "config/text.h"

namespace mcaat {

namespace {

/// Log probability of something that cannot happen.
constexpr double kImpossible = -std::numeric_limits<double>::infinity();

/// Order of the emission columns in a HMMER3 file.
constexpr std::string_view kAminoAcids = "ACDEFGHIKLMNPQRSTVWY";

/// The lines of a profile file and the current position in it.
class LineReader {
  public:
    explicit LineReader(std::istream& in) {
        std::string line;
        while (std::getline(in, line)) {
            lines_.push_back(line);
        }
    }

    bool HasLine() const { return position_ < lines_.size(); }
    const std::string& Line() const { return lines_[position_]; }
    size_t Position() const { return position_; }
    void Advance() { ++position_; }

  private:
    std::vector<std::string> lines_;
    size_t position_ = 0;
};

/// Log probabilities of the amino acids without a profile.
struct Background {
    std::vector<double> match;
    std::vector<double> insert;
};

/// Log probabilities of a line without a label. HMMER3 stores -log(p), and '*' for p = 0.
std::vector<double> ParseScoreLine(const std::string& line) {
    std::vector<double> scores;
    for (const std::string& token : SplitWords(line)) {
        if (token == "*") {
            scores.push_back(kImpossible);
            continue;
        }
        try {
            scores.push_back(-std::stod(token));
        } catch (const std::logic_error&) {
            // Annotations between the scores are not numbers.
        }
    }
    return scores;
}

/// Log probabilities after the label of a line. Throws if one of them is not a number.
std::vector<double> ParseMatchEmissions(const std::vector<std::string>& tokens) {
    std::vector<double> emissions;
    for (size_t i = 1; i < tokens.size() && i <= kAminoAcids.size(); ++i) {
        emissions.push_back(-std::stod(tokens[i]));
    }
    return emissions;
}

/// Reads one line of scores without a label.
std::vector<double> ReadScoreLine(LineReader& reader) {
    if (!reader.HasLine()) return {};
    std::vector<double> scores = ParseScoreLine(reader.Line());
    reader.Advance();
    return scores;
}

/// Reads one line of insert emissions. Returns nothing for an incomplete line.
std::vector<double> ReadInsertEmissions(LineReader& reader) {
    std::vector<double> scores = ReadScoreLine(reader);
    scores.resize(scores.size() >= kAminoAcids.size() ? kAminoAcids.size() : 0);
    return scores;
}

/// Reads the optional COMPO block.
Background ReadBackground(LineReader& reader) {
    if (!reader.HasLine() || reader.Line().find("COMPO") == std::string::npos) return {};
    Background background;
    background.match = ParseMatchEmissions(SplitWords(reader.Line()));
    reader.Advance();
    background.insert = ReadInsertEmissions(reader);
    ReadScoreLine(reader);  // transitions of the begin state
    return background;
}

/// Reads the three lines of a state. Skips one line and returns nothing if no state starts here.
std::optional<ProfileState> ReadState(LineReader& reader) {
    const std::vector<std::string> tokens = SplitWords(reader.Line());
    const bool is_state = !tokens.empty() && std::isdigit(static_cast<unsigned char>(tokens[0][0]));
    ProfileState state;
    try {
        if (is_state) state.match_emissions = ParseMatchEmissions(tokens);
    } catch (const std::exception& e) {
        std::cerr << "Error parsing state at line " << reader.Position() << ": " << e.what()
                  << "\n";
        reader.Advance();
        return std::nullopt;
    }
    reader.Advance();
    if (!is_state) return std::nullopt;
    state.insert_emissions = ReadInsertEmissions(reader);
    state.transitions = ReadScoreLine(reader);
    return state;
}

double ValueOr(const std::vector<double>& values, int index, double fallback) {
    return (index >= 0 && index < static_cast<int>(values.size())) ? values[index] : fallback;
}

double LogOdds(const std::vector<double>& emissions, const std::vector<double>& background,
               int amino_acid) {
    const double uniform = std::log(1.0 / static_cast<double>(kAminoAcids.size()));
    return ValueOr(emissions, amino_acid, kImpossible) - ValueOr(background, amino_acid, uniform);
}

/// True for the line that names the emission columns. The states begin after it.
bool IsColumnHeader(const std::string& line) {
    return StartsWith(line, "HMM") && line.find('A') != std::string::npos;
}

}  // namespace

bool HmmProfile::LoadFromFile(const std::string& filename) {
    std::ifstream in(filename);
    if (!in) {
        std::cerr << "Failed to open file: " << filename << "\n";
        return false;
    }
    LineReader reader(in);
    if (!reader.HasLine()) {
        std::cerr << "Empty file\n";
        return false;
    }

    for (; reader.HasLine() && !IsColumnHeader(reader.Line()); reader.Advance()) {
        ParseHeader(reader.Line());
    }
    reader.Advance();
    reader.Advance();  // names of the transitions

    const Background background = ReadBackground(reader);
    match_background_ = background.match;
    insert_background_ = background.insert;
    while (reader.HasLine() && !StartsWith(reader.Line(), "//")) {
        const std::optional<ProfileState> state = ReadState(reader);
        if (state) states_.push_back(*state);
    }
    return !states_.empty();
}

double HmmProfile::MatchLogOdds(int position, char amino_acid) const {
    if (!HasState(position)) return kImpossible;
    return LogOdds(states_[position - 1].match_emissions, match_background_,
                   AminoAcidToIndex(amino_acid));
}

double HmmProfile::InsertLogOdds(int position, char amino_acid) const {
    if (!HasState(position)) return kImpossible;
    return LogOdds(states_[position - 1].insert_emissions, insert_background_,
                   AminoAcidToIndex(amino_acid));
}

double HmmProfile::TransitionScore(int position, ProfileTransition transition) const {
    if (!HasState(position)) return kImpossible;
    return ValueOr(states_[position - 1].transitions, static_cast<int>(transition), kImpossible);
}

int HmmProfile::AminoAcidToIndex(char amino_acid) {
    const int upper = std::toupper(static_cast<unsigned char>(amino_acid));
    const size_t index = kAminoAcids.find(static_cast<char>(upper));
    return index == std::string_view::npos ? -1 : static_cast<int>(index);
}

double HmmProfile::LogOddsToBits(double log_odds) {
    return log_odds / std::log(2.0);
}

void HmmProfile::ParseHeader(const std::string& line) {
    const std::vector<std::string> tokens = SplitWords(line);
    if (tokens.size() >= 2 && tokens[0] == "LENG") length_ = std::stoi(tokens[1]);
}

bool HmmProfile::HasState(int position) const {
    return position >= 1 && position <= static_cast<int>(states_.size());
}

}  // namespace mcaat
