#ifndef MCAAT_TEST_SUPPORT_H_
#define MCAAT_TEST_SUPPORT_H_

#include <filesystem>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "mcaat/config/settings.h"
#include "sdbg/sdbg.h"

namespace test_support {

/// Folder that is deleted at the end of the test.
class TempDir {
public:
    TempDir();
    ~TempDir();
    TempDir(const TempDir&) = delete;
    TempDir& operator=(const TempDir&) = delete;
    std::string path(const std::string& name = "") const;

private:
    std::filesystem::path root_;
};

/// Collects std::cout while it exists. Keeps test logs readable.
class CapturedOutput {
public:
    CapturedOutput();
    ~CapturedOutput();
    std::string text() const { return buffer_.str(); }

private:
    std::ostringstream buffer_;
    std::streambuf* original_;
};

void write_file(const std::string& path, const std::string& text);
std::string read_file(const std::string& path);

/// Random DNA; the same seed always gives the same sequence.
std::string random_dna(unsigned seed, size_t length);
std::string reverse_complement(const std::string& sequence);

/// Error-free reads that cover the sequence evenly (about 50-fold by default).
std::vector<std::string> tile_reads(const std::string& sequence, size_t read_length = 100, size_t step = 2);
void write_fasta(const std::string& path, const std::vector<std::string>& reads);

/// flank, repeat, spacer, repeat, ..., repeat, flank
struct CrisprLocus {
    CrisprLocus(unsigned seed, int spacer_count, size_t flank = 400);
    std::string repeat;
    std::vector<std::string> spacers;
    std::string sequence;
};

/// de Bruijn graph (k = 23) built with SDBGBuild from the given reads.
class TestGraph {
public:
    explicit TestGraph(const std::vector<std::string>& reads, size_t threads = 2);
    SDBG& graph() { return graph_; }
    /// Folder to pass to --graph.
    std::string folder() const { return dir_.path("graph"); }

private:
    TempDir dir_;
    SDBG graph_;
};

/// Settings with valid values for tests that start behind the command line.
Settings valid_settings(const std::string& output_folder);

/// Text of an array file as PostProcessor writes it.
std::string array_file_text(const std::string& repeat, const std::vector<std::string>& spacers);

/// Two planted Cas genes around an array, with HMM profiles that match them.
/// Built once per test program.
struct CasLocus {
    static CasLocus& instance();
    std::string repeat;
    std::vector<std::string> spacers;
    std::string upstream_protein;    // cas9, on the reverse strand
    std::string upstream_gene;       // coding strand, start to stop codon
    std::string downstream_protein;  // cas1, on the forward strand
    std::string downstream_gene;
    std::string sequence;
    std::unique_ptr<TestGraph> graph;
    std::string profiles_dir() const { return dir_.path("profiles"); }
    std::string rules_csv() const { return dir_.path("rules.csv"); }

private:
    CasLocus();
    TempDir dir_;
};

/// HMMER3 profile that prefers exactly this protein.
void write_profile(const std::string& path, const std::string& name, const std::string& protein);

}  // namespace test_support

#endif  // MCAAT_TEST_SUPPORT_H_
