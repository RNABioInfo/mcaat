#include "support/test_support.h"

#include <atomic>
#include <cctype>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <stdexcept>
#include <string_view>
#include <system_error>
#include <unistd.h>
#include <utility>

#include "graph/graph_builder.h"

namespace mcaat {

namespace fs = std::filesystem;

namespace test_support {

namespace {

constexpr std::string_view kAminoAcids = "ACDEFGHIKLMNPQRSTVWY";

// Lengths in bp. They are typical for CRISPR arrays.
constexpr size_t kRepeatLength = 29;
constexpr size_t kSpacerLength = 33;

/// Unrelated DNA between the array and each of the two Cas genes, in bp.
constexpr size_t kGeneDistance = 40;

/// Unrelated DNA at both ends of the Cas locus, in bp.
constexpr size_t kCasFlank = 1500;

// Shape of the probabilities in a test profile.
constexpr double kMatchProbability = 0.81;
constexpr double kMismatchProbability = 0.01;
constexpr double kBackgroundProbability = 0.05;

std::string CodonOf(char amino_acid) {
    static const std::map<char, std::string> kCodons = {
        {'A', "GCT"}, {'C', "TGC"}, {'D', "GAC"}, {'E', "GAA"}, {'F', "TTC"},
        {'G', "GGC"}, {'H', "CAC"}, {'I', "ATC"}, {'K', "AAA"}, {'L', "CTC"},
        {'M', "ATG"}, {'N', "AAC"}, {'P', "CCG"}, {'Q', "CAG"}, {'R', "CGT"},
        {'S', "AGC"}, {'T', "ACC"}, {'V', "GTC"}, {'W', "TGG"}, {'Y', "TAC"}};
    return kCodons.at(amino_acid);
}

std::string RandomProtein(unsigned seed, size_t length) {
    std::mt19937 random(seed);
    std::string protein = "M";
    while (protein.size() < length) {
        protein += kAminoAcids[random() % kAminoAcids.size()];
    }
    return protein;
}

std::string GeneOf(const std::string& protein) {
    std::string gene;
    for (const char amino_acid : protein) {
        gene += CodonOf(amino_acid);
    }
    return gene + "TAA";
}

/// Takes the bits of mt19937 directly. The C++ standard fixes its output, but not the output of
/// the distributions.
char RandomBase(std::mt19937& random) {
    return "ACGT"[random() >> 30];
}

/// DNA without TG or CA, so without a start codon on either strand.
std::string QuietDna(std::mt19937& random, size_t length) {
    std::string sequence;
    while (sequence.size() < length) {
        const char base = RandomBase(random);
        const bool start_like = !sequence.empty() && ((sequence.back() == 'T' && base == 'G') ||
                                                      (sequence.back() == 'C' && base == 'A'));
        if (!start_like) sequence += base;
    }
    return sequence;
}

/// The first QuietDna() that the condition accepts.
template <typename Accept>
std::string QuietDnaIf(std::mt19937& random, size_t length, Accept accept) {
    while (true) {
        const std::string sequence = QuietDna(random, length);
        if (accept(sequence)) return sequence;
    }
}

}  // namespace

TempDir::TempDir() {
    static std::atomic<int> counter{0};
    root_ = fs::temp_directory_path() /
            ("mcaat_test_" + std::to_string(getpid()) + "_" + std::to_string(counter++));
    fs::create_directories(root_);
}

TempDir::~TempDir() {
    // A folder that stays behind must not fail the test, and a destructor must not throw.
    std::error_code ignored;
    fs::remove_all(root_, ignored);
}

std::string TempDir::Path(const std::string& name) const {
    return name.empty() ? root_.string() : (root_ / name).string();
}

CapturedOutput::CapturedOutput() : original_(std::cout.rdbuf(buffer_.rdbuf())) {}

CapturedOutput::~CapturedOutput() {
    std::cout.rdbuf(original_);
}

CommandLine::CommandLine(std::vector<std::string> arguments) : arguments_(std::move(arguments)) {
    for (std::string& argument : arguments_) {
        argv_.push_back(argument.data());
    }
}

int RunQuietly(int (*command)(int argc, char** argv), std::vector<std::string> arguments) {
    CommandLine command_line(std::move(arguments));
    const CapturedOutput quiet;
    return command(command_line.Argc(), command_line.Argv());
}

void WriteFile(const std::string& path, const std::string& text) {
    fs::create_directories(fs::path(path).parent_path());
    std::ofstream out(path);
    out << text;
    if (!out) throw std::runtime_error("cannot write " + path);
}

std::string ReadFile(const std::string& path) {
    std::ifstream in(path);
    std::ostringstream text;
    text << in.rdbuf();
    return text.str();
}

std::string RandomDna(unsigned seed, size_t length) {
    std::mt19937 random(seed);
    std::string sequence(length, 'A');
    for (char& base : sequence) {
        base = RandomBase(random);
    }
    return sequence;
}

std::string ReverseComplement(const std::string& sequence) {
    std::string result(sequence.rbegin(), sequence.rend());
    for (char& base : result) {
        base = base == 'A' ? 'T' : base == 'T' ? 'A' : base == 'C' ? 'G' : 'C';
    }
    return result;
}

std::vector<std::string> TileReads(const std::string& sequence, size_t read_length, size_t step) {
    std::vector<std::string> reads;
    for (size_t start = 0; start + read_length <= sequence.size(); start += step) {
        reads.push_back(sequence.substr(start, read_length));
    }
    return reads;
}

void WriteFasta(const std::string& path, const std::vector<std::string>& reads) {
    std::string text;
    for (size_t i = 0; i < reads.size(); ++i) {
        text += ">r" + std::to_string(i) + "\n" + reads[i] + "\n";
    }
    WriteFile(path, text);
}

CrisprLocus::CrisprLocus(unsigned seed, int spacer_count, size_t flank)
    : repeat(RandomDna(seed, kRepeatLength)) {
    sequence = RandomDna(seed + 1, flank);
    for (int i = 0; i < spacer_count; ++i) {
        spacers.push_back(RandomDna(seed + 1000 + i, kSpacerLength));
        sequence += repeat + spacers.back();
    }
    sequence += repeat + RandomDna(seed + 2, flank);
}

TestGraph::TestGraph(const std::vector<std::string>& reads, size_t threads) {
    WriteFasta(dir_.Path("reads.fa"), reads);
    Settings settings = ValidSettings(dir_.Path());
    settings.input_files = dir_.Path("reads.fa");
    settings.threads = threads;
    const CapturedOutput quiet;
    BuildGraphFiles(settings);
    graph_.LoadFromFile(settings.GraphPrefix().c_str());
}

Settings ValidSettings(const std::string& output_folder) {
    Settings settings;
    settings.output_folder = output_folder;
    settings.graph_folder = output_folder + "/graph";
    settings.cycles_folder = output_folder + "/cycles";
    settings.threads = 1;
    settings.ram = 1.0;
    return settings;
}

std::string ArrayFileText(const std::string& repeat, const std::vector<std::string>& spacers) {
    std::string text =
        "# comment\n>Array_1  spacers=" + std::to_string(spacers.size()) + "\n" + repeat + "\n";
    for (const std::string& spacer : spacers) {
        text += "        " + repeat + "\t" + spacer + "\n";
    }
    return text + "\n";
}

CasLocus& CasLocus::Instance() {
    static CasLocus locus;
    return locus;
}

CasLocus::CasLocus()
    : upstream_protein(RandomProtein(1, 180)),
      upstream_gene(GeneOf(upstream_protein)),
      downstream_protein(RandomProtein(2, 220)),
      downstream_gene(GeneOf(downstream_protein)) {
    std::mt19937 random(5);
    repeat = QuietDna(random, 36);
    // The gene search leaves the last repeat along the path whose next base sorts last,
    // so no spacer may compete with the way out of the array.
    std::string array;
    for (int i = 0; i < 6; ++i) {
        spacers.push_back(QuietDnaIf(
            random, 30, [](const std::string& s) { return s.front() != 'T' && s.back() != 'A'; }));
        array += repeat + spacers.back();
    }
    sequence =
        RandomDna(21, kCasFlank) + ReverseComplement(upstream_gene) +
        QuietDnaIf(random, kGeneDistance, [](const std::string& s) { return s.back() == 'A'; }) +
        array + repeat +
        QuietDnaIf(random, kGeneDistance, [](const std::string& s) { return s.front() == 'T'; }) +
        downstream_gene + RandomDna(22, kCasFlank);
    WriteProfile(dir_.Path("profiles/cas9_II-A_1.hmm"), "cas9_II-A_1", upstream_protein);
    WriteProfile(dir_.Path("profiles/cas1_II-A_1.hmm"), "cas1_II-A_1", downstream_protein);
    WriteFile(dir_.Path("rules.csv"),
              "type_class,mandatory_profiles,accessory_profiles,min_mandatory,min_genes,max_genes,"
              "db_count\n"
              "I-E,cas3;cas8e,cas1,1,1,8,100\n"
              "II-A,cas9;csn2,cas2;cas1,1,1,4,1231\n");
    graph = std::make_unique<TestGraph>(TileReads(sequence));
}

void WriteProfile(const std::string& path, const std::string& name, const std::string& protein) {
    const auto scores = [](const std::vector<double>& probabilities) {
        std::ostringstream line;
        line << std::fixed << std::setprecision(5);
        for (const double probability : probabilities) {
            line << " " << -std::log(probability);
        }
        return line.str();
    };
    const std::string background =
        scores(std::vector<double>(kAminoAcids.size(), kBackgroundProbability));
    const std::string transitions = scores({.98, .01, .01, .6, .4, .6, .4});
    std::ostringstream out;
    out << "HMMER3/f\nNAME  " << name << "\nLENG  " << protein.size()
        << "\nALPH  amino\nHMM         ";
    for (const char amino_acid : kAminoAcids) {
        out << " " << amino_acid;
    }
    out << "\n            m->m m->i m->d i->m i->i d->m d->d\n  COMPO  " << background
        << "\n         " << background << "\n         " << transitions << "\n";
    for (size_t i = 0; i < protein.size(); ++i) {
        std::vector<double> emissions(kAminoAcids.size(), kMismatchProbability);
        emissions[kAminoAcids.find(protein[i])] = kMatchProbability;
        out << "  " << i + 1 << " " << scores(emissions) << " " << i + 1 << " "
            << static_cast<char>(std::tolower(static_cast<unsigned char>(protein[i])))
            << " - - -\n         " << background << "\n         " << transitions << "\n";
    }
    WriteFile(path, out.str() + "//\n");
}

}  // namespace test_support

}  // namespace mcaat
