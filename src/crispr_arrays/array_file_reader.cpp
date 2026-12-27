#include "crispr_arrays/array_file_reader.h"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iterator>

#include "config/text.h"
#include "crispr_arrays/array_writer.h"
#include "graph/sequence_to_path.h"

namespace mcaat {

namespace fs = std::filesystem;

namespace {

/// Removes blanks at the end. Text that contains only blanks is returned unchanged.
std::string TrimRight(const std::string& text) {
    const size_t last = text.find_last_not_of(kWhitespace);
    return last == std::string::npos ? text : text.substr(0, last + 1);
}

/// The second tab-separated field, empty when there is none.
std::string SpacerField(const std::string& line) {
    const size_t tab = line.find('\t');
    return tab == std::string::npos ? "" : TrimRight(line.substr(tab + 1));
}

/// True for the names that WriteArrays() gives to its files.
bool IsArrayFile(const fs::directory_entry& entry) {
    return entry.is_regular_file() && entry.path().extension() == ".txt" &&
           entry.path().filename().string().find(kArrayFilePrefix) != std::string::npos;
}

}  // namespace

std::vector<MappedArray> ReadMappedArrays(const std::string& arrays_file, const SDBG& sdbg) {
    std::ifstream in(arrays_file);
    if (!in) return {};

    std::vector<MappedArray> arrays;
    std::string line;
    while (std::getline(in, line)) {
        while (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        if (line.empty() || line[0] == '#') continue;
        if (line[0] == '>') {
            arrays.emplace_back();
            continue;
        }
        if (arrays.empty()) continue;

        MappedArray& array = arrays.back();
        const bool is_indented = line[0] == ' ' || line[0] == '\t';
        const bool has_repeat = !array.repeat_sequence.empty();
        if (!is_indented && !has_repeat) {
            array.repeat_sequence = TrimRight(line);
            array.repeat_path = SequenceToNodePath(array.repeat_sequence, sdbg);
        } else if (is_indented && has_repeat) {
            const std::string spacer = SpacerField(line);
            if (!spacer.empty()) {
                array.spacer_node_paths.push_back(SequenceToNodePath(spacer, sdbg));
            }
        }
    }
    return arrays;
}

std::vector<MappedArray> ReadMappedArraysFromFolder(const std::string& arrays_folder,
                                                    const SDBG& sdbg) {
    if (!fs::is_directory(arrays_folder)) return {};
    std::vector<fs::path> files;
    for (const fs::directory_entry& entry : fs::directory_iterator(arrays_folder)) {
        if (IsArrayFile(entry)) files.push_back(entry.path());
    }
    std::sort(files.begin(), files.end());

    std::vector<MappedArray> arrays;
    for (const fs::path& file : files) {
        std::vector<MappedArray> arrays_in_file = ReadMappedArrays(file.string(), sdbg);
        std::move(arrays_in_file.begin(), arrays_in_file.end(), std::back_inserter(arrays));
    }
    return arrays;
}

}  // namespace mcaat
