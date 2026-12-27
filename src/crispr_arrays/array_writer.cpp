#include "crispr_arrays/array_writer.h"

#include <fstream>
#include <iostream>
#include <sstream>

#include "config/text.h"

namespace mcaat {

namespace {

constexpr size_t kMaxLinesPerFile = 10000;

/// Name, consensus and the empty line at the end of an array.
constexpr size_t kLinesWithoutSpacers = 3;

size_t CountSpacers(const std::vector<CrisprArray>& arrays) {
    size_t count = 0;
    for (const CrisprArray& array : arrays) {
        count += array.spacers.size();
    }
    return count;
}

/// Lines of one array in the file.
size_t CountLines(const CrisprArray& array) {
    return array.spacers.size() + kLinesWithoutSpacers;
}

std::string MakeHeader(const std::vector<CrisprArray>& arrays) {
    std::ostringstream header;
    header << "# MCAAT — CRISPR Array Output\n"
           << "# Generated : " << FormatLocalTime(kReadableTimeFormat) << "\n"
           << "# Arrays    : " << arrays.size() << "\n"
           << "# Spacers   : " << CountSpacers(arrays) << "\n\n";
    return header.str();
}

void WriteArray(std::ofstream& out, const CrisprArray& array, size_t number) {
    const std::string repeat = array.observed_repeat == array.consensus
                                   ? std::string(array.consensus.size(), '-')
                                   : array.observed_repeat;
    out << ">Array_" << number << "  spacers=" << array.spacers.size() << "\n"
        << array.consensus << "\n";
    for (const std::string& spacer : array.spacers) {
        out << "        " << repeat << "\t" << spacer << "\n";
    }
    out << "\n";
}

}  // namespace

void WriteArrays(const std::vector<CrisprArray>& arrays, const std::string& output_folder) {
    const std::string header = MakeHeader(arrays);
    std::ofstream out;
    int file_count = 0;
    size_t line_count = 0;
    const auto open_next_file = [&] {
        const std::string path =
            output_folder + "/" + kArrayFilePrefix + std::to_string(++file_count) + ".txt";
        out = std::ofstream(path);
        out << header;
        line_count = 0;
        std::cout << "  ▸ Writing " << path << std::endl;
    };

    open_next_file();
    for (size_t i = 0; i < arrays.size(); ++i) {
        if (line_count > 0 && line_count + CountLines(arrays[i]) > kMaxLinesPerFile) {
            open_next_file();
        }
        WriteArray(out, arrays[i], i + 1);
        line_count += CountLines(arrays[i]);
    }
    std::cout << "  ▸ Arrays: " << arrays.size() << "   Spacers: " << CountSpacers(arrays)
              << "   Files: " << file_count << std::endl;
}

}  // namespace mcaat
