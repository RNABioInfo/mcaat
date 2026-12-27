#include "cas/cas_writer.h"

#include <cstddef>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <stdexcept>

#include "config/text.h"

namespace mcaat {

namespace fs = std::filesystem;

namespace {

constexpr size_t kProteinLineWidth = 70;
constexpr size_t kSeparatorWidth = 80;

/// Lines of the longest file header. A file with only a header takes a system of any length.
constexpr int kHeaderLines = 5;

/// Lines of a system without its genes: separator, system, repeat and two blank lines.
constexpr int kSystemLines = 5;

/// Lines of a gene without its protein: the scores and a blank line.
constexpr int kGeneLines = 2;

/// The first line of a system: its number, type, size and side, and why the search stopped.
std::string FormatSystemLine(const CasCassette& cassette, int array_number) {
    std::ostringstream line;
    line << "Array  " << std::setw(4) << array_number << "   subtype  "
         << (cassette.detected_type.empty() ? kUnknownType : cassette.detected_type) << "   span  "
         << cassette.total_distance_bp << " bp   direction  "
         << (cassette.direction == SearchDirection::kDownstream ? "downstream" : "upstream");
    if (!cassette.stop_reason_code.empty() && cassette.stop_reason_code != kLimitReached) {
        line << "   stopped  " << cassette.stop_reason_code;
    }
    return line.str();
}

std::string FormatGeneLine(const DetectedCasGene& gene) {
    std::ostringstream line;
    line << "  " << std::left << std::setw(12) << gene.gene_family << std::right << "score  "
         << std::fixed << std::setprecision(2) << gene.normalized_score << "   length  "
         << std::setw(4) << gene.amino_acids.size() << " aa   offset  " << std::setw(6)
         << gene.distance_from_repeat << " bp";
    if (gene.is_putative) line << "   [putative]";
    return line.str();
}

/// Lines of a system in the file.
int CountLines(const CasCassette& cassette) {
    int lines = kSystemLines;
    for (const DetectedCasGene& gene : cassette.genes) {
        const size_t length = gene.amino_acids.size();
        lines +=
            kGeneLines + static_cast<int>((length + kProteinLineWidth - 1) / kProteinLineWidth);
    }
    return lines;
}

}  // namespace

CasWriter::CasWriter(const std::string& output_dir, int max_lines_per_file)
    : output_dir_(output_dir),
      max_lines_per_file_(max_lines_per_file),
      generated_at_(FormatLocalTime(kReadableTimeFormat)) {
    fs::create_directories(output_dir_);
    OpenFile(1);
    WriteFileHeader();
    WriteLine("");
}

int CasWriter::Write(const ArrayCassettes& results) {
    for (const auto& [repeat, cassettes] : results) {
        for (const CasCassette& cassette : cassettes) {
            if (cassette.genes.empty()) continue;
            ++total_systems_;
            total_genes_ += static_cast<int>(cassette.genes.size());
        }
    }
    OpenFile(1);
    WriteFileHeader();
    WriteLine("Systems    " + std::to_string(total_systems_));
    WriteLine("Genes      " + std::to_string(total_genes_));
    WriteLine("");

    int array_number = 0;
    for (const auto& [repeat, cassettes] : results) {
        ++array_number;
        for (const CasCassette& cassette : cassettes) {
            if (!cassette.genes.empty()) WriteSystem(repeat, cassette, array_number);
        }
    }
    std::cout << "  ▸ Cas output: " << total_systems_ << " systems, " << total_genes_ << " genes  ("
              << file_index_ << " file" << (file_index_ > 1 ? "s" : "") << ")\n";
    return systems_written_;
}

void CasWriter::WriteFileHeader() {
    WriteLine("MCAAT  Cas Gene Detection  v2.0.0");
    WriteLine("Generated  " + generated_at_);
}

void CasWriter::WriteSystem(const std::string& repeat, const CasCassette& cassette,
                            int array_number) {
    if (line_count_ > kHeaderLines && line_count_ + CountLines(cassette) > max_lines_per_file_) {
        OpenFile(file_index_ + 1);
        WriteFileHeader();
        WriteLine("");
    }
    WriteLine(std::string(kSeparatorWidth, '='));
    WriteLine(FormatSystemLine(cassette, array_number));
    WriteLine("Repeat     " + (repeat.empty() ? "(unknown)" : repeat));
    WriteLine("");
    for (const DetectedCasGene& gene : cassette.genes) {
        WriteGene(gene);
    }
    ++systems_written_;
}

void CasWriter::WriteGene(const DetectedCasGene& gene) {
    WriteLine(FormatGeneLine(gene));
    if (gene.amino_acids.empty()) WriteLine("  (no sequence)");
    for (size_t i = 0; i < gene.amino_acids.size(); i += kProteinLineWidth) {
        WriteLine("  " + gene.amino_acids.substr(i, kProteinLineWidth));
    }
    WriteLine("");
}

void CasWriter::WriteLine(const std::string& line) {
    out_ << line << "\n";
    ++line_count_;
}

/// Closes the current file and starts an empty one.
void CasWriter::OpenFile(int file_index) {
    if (out_.is_open()) out_.close();
    file_index_ = file_index;
    line_count_ = 0;
    out_.open(CurrentFilePath(), std::ios::out | std::ios::trunc);
    if (!out_) throw std::runtime_error("CasWriter: cannot open " + CurrentFilePath());
}

std::string CasWriter::CurrentFilePath() const {
    const std::string name = "CAS_Systems_" + std::to_string(file_index_) + ".txt";
    return (fs::path(output_dir_) / name).string();
}

}  // namespace mcaat
