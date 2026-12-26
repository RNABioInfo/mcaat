#include "support/test_support.h"

#include <algorithm>
#include <atomic>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <random>
#include <stdexcept>

#include <unistd.h>

#include "mcaat/graph/sdbg_build.h"

namespace fs = std::filesystem;

namespace test_support {

TempDir::TempDir() {
    static std::atomic<int> counter{0};
    root_ = fs::temp_directory_path() /
            ("mcaat_test_" + std::to_string(getpid()) + "_" + std::to_string(counter++));
    fs::create_directories(root_);
}

TempDir::~TempDir() {
    std::error_code ec;
    fs::remove_all(root_, ec);
}

std::string TempDir::path(const std::string& name) const {
    return name.empty() ? root_.string() : (root_ / name).string();
}

CapturedOutput::CapturedOutput() : original_(std::cout.rdbuf(buffer_.rdbuf())) {}
CapturedOutput::~CapturedOutput() { std::cout.rdbuf(original_); }

void write_file(const std::string& path, const std::string& text) {
    fs::create_directories(fs::path(path).parent_path());
    std::ofstream out(path);
    out << text;
    if (!out) throw std::runtime_error("cannot write " + path);
}

std::string read_file(const std::string& path) {
    std::ifstream in(path);
    std::ostringstream text;
    text << in.rdbuf();
    return text.str();
}

std::string random_dna(unsigned seed, size_t length) {
    // mt19937 is specified exactly; distributions are not, so take the bits directly.
    std::mt19937 random(seed);
    std::string sequence(length, 'A');
    for (char& base : sequence) base = "ACGT"[random() >> 30];
    return sequence;
}

std::string reverse_complement(const std::string& sequence) {
    std::string result(sequence.rbegin(), sequence.rend());
    for (char& base : result) base = base == 'A' ? 'T' : base == 'T' ? 'A' : base == 'C' ? 'G' : 'C';
    return result;
}

std::vector<std::string> tile_reads(const std::string& sequence, size_t read_length, size_t step) {
    std::vector<std::string> reads;
    for (size_t start = 0; start + read_length <= sequence.size(); start += step)
        reads.push_back(sequence.substr(start, read_length));
    return reads;
}

void write_fasta(const std::string& path, const std::vector<std::string>& reads) {
    std::string text;
    for (size_t i = 0; i < reads.size(); ++i) text += ">r" + std::to_string(i) + "\n" + reads[i] + "\n";
    write_file(path, text);
}

CrisprLocus::CrisprLocus(unsigned seed, int spacer_count, size_t flank) : repeat(random_dna(seed, 29)) {
    sequence = random_dna(seed + 1, flank);
    for (int i = 0; i < spacer_count; ++i) {
        spacers.push_back(random_dna(seed + 1000 + i, 33));
        sequence += repeat + spacers.back();
    }
    sequence += repeat + random_dna(seed + 2, flank);
}

TestGraph::TestGraph(const std::vector<std::string>& reads, size_t threads) {
    write_fasta(dir_.path("reads.fa"), reads);
    Settings settings = valid_settings(dir_.path());
    settings.input_files = dir_.path("reads.fa");
    settings.threads = threads;
    CapturedOutput quiet;
    SDBGBuild build(settings);
    graph_.LoadFromFile(settings.graph_prefix().c_str());
}

Settings valid_settings(const std::string& output_folder) {
    Settings settings;
    settings.output_folder = output_folder;
    settings.graph_folder = output_folder + "/graph";
    settings.cycles_folder = output_folder + "/cycles";
    settings.threads = 1;
    settings.ram = 1.0;
    return settings;
}

std::string array_file_text(const std::string& repeat, const std::vector<std::string>& spacers) {
    std::string text = "# comment\n>Array_1  spacers=" + std::to_string(spacers.size()) + "\n" + repeat + "\n";
    for (const auto& spacer : spacers) text += "        " + repeat + "\t" + spacer + "\n";
    return text + "\n";
}

namespace {

const std::string AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY";

std::string codon_of(char amino_acid) {
    static const std::map<char, std::string> codons = {
        {'A', "GCT"}, {'C', "TGC"}, {'D', "GAC"}, {'E', "GAA"}, {'F', "TTC"}, {'G', "GGC"}, {'H', "CAC"},
        {'I', "ATC"}, {'K', "AAA"}, {'L', "CTC"}, {'M', "ATG"}, {'N', "AAC"}, {'P', "CCG"}, {'Q', "CAG"},
        {'R', "CGT"}, {'S', "AGC"}, {'T', "ACC"}, {'V', "GTC"}, {'W', "TGG"}, {'Y', "TAC"}};
    return codons.at(amino_acid);
}

std::string random_protein(unsigned seed, size_t length) {
    std::mt19937 random(seed);
    std::string protein = "M";
    while (protein.size() < length) protein += AMINO_ACIDS[random() % AMINO_ACIDS.size()];
    return protein;
}

std::string gene_of(const std::string& protein) {
    std::string gene;
    for (char amino_acid : protein) gene += codon_of(amino_acid);
    return gene + "TAA";
}

/// DNA without TG or CA, so without a start codon on either strand.
std::string quiet_dna(std::mt19937& random, size_t length) {
    std::string sequence;
    while (sequence.size() < length) {
        const char base = "ACGT"[random() >> 30];
        const bool start_like = !sequence.empty() && ((sequence.back() == 'T' && base == 'G') ||
                                                      (sequence.back() == 'C' && base == 'A'));
        if (!start_like) sequence += base;
    }
    return sequence;
}

template <typename Accept>
std::string quiet_dna_if(std::mt19937& random, size_t length, Accept accept) {
    while (true) {
        const std::string sequence = quiet_dna(random, length);
        if (accept(sequence)) return sequence;
    }
}

}  // namespace

void write_profile(const std::string& path, const std::string& name, const std::string& protein) {
    auto scores = [](const std::vector<double>& probabilities) {
        std::ostringstream line;
        line << std::fixed << std::setprecision(5);
        for (double p : probabilities) line << " " << -std::log(p);
        return line.str();
    };
    const std::string background = scores(std::vector<double>(AMINO_ACIDS.size(), 0.05));
    const std::string transitions = scores({.98, .01, .01, .6, .4, .6, .4});
    std::ostringstream out;
    out << "HMMER3/f\nNAME  " << name << "\nLENG  " << protein.size() << "\nALPH  amino\nHMM         ";
    for (char amino_acid : AMINO_ACIDS) out << " " << amino_acid;
    out << "\n            m->m m->i m->d i->m i->i d->m d->d\n  COMPO  " << background << "\n         "
        << background << "\n         " << transitions << "\n";
    for (size_t i = 0; i < protein.size(); ++i) {
        std::vector<double> emissions(AMINO_ACIDS.size(), 0.01);
        emissions[AMINO_ACIDS.find(protein[i])] = 0.81;
        out << "  " << i + 1 << " " << scores(emissions) << " " << i + 1 << " "
            << static_cast<char>(std::tolower(protein[i])) << " - - -\n         " << background
            << "\n         " << transitions << "\n";
    }
    write_file(path, out.str() + "//\n");
}

CasLocus& CasLocus::instance() {
    static CasLocus locus;
    return locus;
}

CasLocus::CasLocus()
    : upstream_protein(random_protein(1, 180)),
      upstream_gene(gene_of(upstream_protein)),
      downstream_protein(random_protein(2, 220)),
      downstream_gene(gene_of(downstream_protein)) {
    std::mt19937 random(5);
    repeat = quiet_dna(random, 36);
    // The gene search leaves the last repeat along the path whose next base sorts last,
    // so no spacer may compete with the way out of the array.
    std::string array;
    for (int i = 0; i < 6; ++i) {
        spacers.push_back(quiet_dna_if(random, 30, [](const auto& s) { return s.front() != 'T' && s.back() != 'A'; }));
        array += repeat + spacers.back();
    }
    sequence = random_dna(21, 1500) + reverse_complement(upstream_gene) +
               quiet_dna_if(random, 40, [](const auto& s) { return s.back() == 'A'; }) + array + repeat +
               quiet_dna_if(random, 40, [](const auto& s) { return s.front() == 'T'; }) + downstream_gene +
               random_dna(22, 1500);
    write_profile(dir_.path("profiles/cas9_II-A_1.hmm"), "cas9_II-A_1", upstream_protein);
    write_profile(dir_.path("profiles/cas1_II-A_1.hmm"), "cas1_II-A_1", downstream_protein);
    write_file(dir_.path("rules.csv"),
               "type_class,mandatory_profiles,accessory_profiles,min_mandatory,min_genes,max_genes,db_count\n"
               "I-E,cas3;cas8e,cas1,1,1,8,100\n"
               "II-A,cas9;csn2,cas2;cas1,1,1,4,1231\n");
    graph = std::make_unique<TestGraph>(tile_reads(sequence));
}

}  // namespace test_support
