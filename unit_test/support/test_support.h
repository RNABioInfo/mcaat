#ifndef MCAAT_SUPPORT_TEST_SUPPORT_H_
#define MCAAT_SUPPORT_TEST_SUPPORT_H_

#include <cstddef>
#include <filesystem>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "sdbg/sdbg.h"

#include "config/settings.h"

namespace mcaat {

namespace test_support {

/// Folder that is deleted at the end of the test.
class TempDir {
  public:
    /// Creates an empty folder with a name of its own.
    TempDir();
    ~TempDir();
    TempDir(const TempDir&) = delete;
    TempDir& operator=(const TempDir&) = delete;

    /// Path of a file in the folder, or of the folder itself.
    std::string Path(const std::string& name = "") const;

  private:
    std::filesystem::path root_;
};

/// Collects std::cout while it exists. Keeps test logs readable.
class CapturedOutput {
  public:
    /// Redirects std::cout until the object is gone.
    CapturedOutput();
    ~CapturedOutput();
    CapturedOutput(const CapturedOutput&) = delete;
    CapturedOutput& operator=(const CapturedOutput&) = delete;

    /// Everything that was printed so far.
    std::string Text() const { return buffer_.str(); }

  private:
    std::ostringstream buffer_;
    std::streambuf* original_;
};

/// Command line in the form that main() receives it.
class CommandLine {
  public:
    /// The first argument is the name of the program or subcommand.
    explicit CommandLine(std::vector<std::string> arguments);
    CommandLine(const CommandLine&) = delete;  ///< argv_ points into arguments_
    CommandLine& operator=(const CommandLine&) = delete;

    /// Number of arguments, with the name.
    int Argc() const { return static_cast<int>(argv_.size()); }

    /// The arguments. Valid as long as the object exists.
    char** Argv() { return argv_.data(); }

  private:
    std::vector<std::string> arguments_;
    std::vector<char*> argv_;
};

/// Runs a command with its output on std::cout hidden. Returns its exit code.
int RunQuietly(int (*command)(int argc, char** argv), std::vector<std::string> arguments);

/// Writes a text file and creates its folder when needed.
void WriteFile(const std::string& path, const std::string& text);

/// Whole content of a file, empty when it cannot be opened.
std::string ReadFile(const std::string& path);

/// Random DNA; the same seed always gives the same sequence.
std::string RandomDna(unsigned seed, size_t length);

/// The other strand, read in its own direction. Accepts only A, C, G and T.
std::string ReverseComplement(const std::string& sequence);

/// Error-free reads that cover the sequence evenly (about 50-fold by default).
std::vector<std::string> TileReads(const std::string& sequence, size_t read_length = 100,
                                   size_t step = 2);

/// Writes the reads as FASTA records r0, r1, ...
void WriteFasta(const std::string& path, const std::vector<std::string>& reads);

/// A random CRISPR array: flank, repeat, spacer, repeat, ..., repeat, flank.
struct CrisprLocus {
    /// flank: bases on each side of the array.
    CrisprLocus(unsigned seed, int spacer_count, size_t flank = 400);

    std::string repeat;                ///< the same for all units
    std::vector<std::string> spacers;  ///< in array order
    std::string sequence;              ///< the whole locus with both flanks
};

/// de Bruijn graph with k = kKmerSize, built from the given reads.
class TestGraph {
  public:
    /// Builds the graph in a temporary folder and loads it.
    explicit TestGraph(const std::vector<std::string>& reads, size_t threads = 2);

    /// The loaded graph. Tests may invalidate nodes.
    SDBG& Graph() { return graph_; }

    /// Folder to pass to --graph.
    std::string Folder() const { return dir_.Path("graph"); }

  private:
    TempDir dir_;
    SDBG graph_;
};

/// Settings with valid values for tests that start behind the command line.
Settings ValidSettings(const std::string& output_folder);

/// Text of an array file as ArrayBuilder writes it.
std::string ArrayFileText(const std::string& repeat, const std::vector<std::string>& spacers);

/// Two planted Cas genes around an array, with HMM profiles that match them.
/// Built once per test program.
struct CasLocus {
    /// The locus that all tests share.
    static CasLocus& Instance();

    /// Folder with the profiles of both genes.
    std::string ProfilesDir() const { return dir_.Path("profiles"); }

    /// Rules file with the subtype of the locus.
    std::string RulesCsv() const { return dir_.Path("rules.csv"); }

    std::string repeat;                ///< the same for all units
    std::vector<std::string> spacers;  ///< in array order
    std::string upstream_protein;      ///< cas9, on the reverse strand
    std::string upstream_gene;         ///< coding strand, start to stop codon
    std::string downstream_protein;    ///< cas1, on the forward strand
    std::string downstream_gene;       ///< coding strand, start to stop codon
    std::string sequence;              ///< the whole locus
    std::unique_ptr<TestGraph> graph;  ///< graph of the sequence

  private:
    CasLocus();

    TempDir dir_;
};

/// HMMER3 profile that prefers exactly this protein.
void WriteProfile(const std::string& path, const std::string& name, const std::string& protein);

}  // namespace test_support

}  // namespace mcaat

#endif  // MCAAT_SUPPORT_TEST_SUPPORT_H_
