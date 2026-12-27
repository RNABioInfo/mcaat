#ifndef MCAAT_CAS_CAS_WRITER_H_
#define MCAAT_CAS_CAS_WRITER_H_

#include <fstream>
#include <string>

#include "cas/cas_types.h"

namespace mcaat {

/// Writes Cas systems as text to CAS_Systems_1.txt, CAS_Systems_2.txt, ...
///
/// A system is one cassette with at least one gene:
///
///     ================================================================================
///     Array     1   subtype  I-E   span  4832 bp   direction  downstream
///     Repeat     ATCGATCGATCGATCGATCGATCG
///
///       cas8e       score  0.82   length   144 aa   offset     127 bp
///       MKLQELIAKNDEIQLAQRFVEDLKSKDQHPQLPSSFLDDLFKAKEAGKPIVEQVFKQMKQILQMKLQ
///       ELIAKNDEIQLAQRFVEDLKS
class CasWriter {
  public:
    /// Most lines of a file. A system is never split, so a very long one can exceed the limit.
    static constexpr int kDefaultMaxLines = 20000;

    /// Creates the folder and the first file. Throws if the file cannot be opened.
    explicit CasWriter(const std::string& output_dir, int max_lines_per_file = kDefaultMaxLines);

    /// Writes all systems. Starts again with the first file. Returns the number of systems that
    /// this writer has written.
    int Write(const ArrayCassettes& results);

  private:
    void WriteFileHeader();
    void WriteSystem(const std::string& repeat, const CasCassette& cassette, int array_number);
    void WriteGene(const DetectedCasGene& gene);
    void WriteLine(const std::string& line);
    void OpenFile(int file_index);
    std::string CurrentFilePath() const;

    std::string output_dir_;
    int max_lines_per_file_;
    std::string generated_at_;
    int file_index_ = 1;
    int line_count_ = 0;  ///< lines in the current file
    int systems_written_ = 0;
    int total_systems_ = 0;
    int total_genes_ = 0;
    std::ofstream out_;
};

}  // namespace mcaat

#endif  // MCAAT_CAS_CAS_WRITER_H_
