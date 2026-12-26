#include "mcaat/graph/array_to_nodes.h"

#include <algorithm>
#include <filesystem>
#include <fstream>

uint8_t EncodeBase(char c) {
    switch (c) {
        case 'A': case 'a': return 1;
        case 'C': case 'c': return 2;
        case 'G': case 'g': return 3;
        case 'T': case 't': return 4;
        default:             return 0;
    }
}

std::vector<uint64_t> SequenceToNodePath(const std::string& seq,
                                                 const SDBG& sdbg) {
    const uint32_t k = sdbg.k();
    std::vector<uint64_t> path;
    if (seq.size() < k) return path;

    path.reserve(seq.size() - k + 1);
    std::vector<uint8_t> encoded(k);

    for (size_t i = 0; i + k <= seq.size(); ++i) {
        bool valid = true;
        for (uint32_t j = 0; j < k; ++j) {
            uint8_t c = EncodeBase(seq[i + j]);
            if (c == 0) { valid = false; break; }
            encoded[j] = c;
        }
        if (!valid) continue;

        uint64_t node = sdbg.IndexBinarySearch(encoded.data());
        if (node != SDBG::kNullID && sdbg.IsValidEdge(node)) {
            path.push_back(node);
        }
    }
    return path;
}

std::vector<CRISPRPostProcessor::FilteredArray>
BuildFilteredArrays(const std::string& arrays_file, const SDBG& sdbg) {
    std::vector<CRISPRPostProcessor::FilteredArray> result;

    std::ifstream f(arrays_file);
    if (!f.is_open()) return result;

    CRISPRPostProcessor::FilteredArray current;
    bool in_array    = false;
    bool repeat_set  = false;

    // Flush accumulated array into result (even if repeat_path is empty)
    auto flush = [&]() {
        if (in_array) {
            result.push_back(std::move(current));
        }
        current      = CRISPRPostProcessor::FilteredArray{};
        in_array     = false;
        repeat_set   = false;
    };

    std::string line;
    while (std::getline(f, line)) {
        // Strip trailing CR/LF
        while (!line.empty() && (line.back() == '\r' || line.back() == '\n'))
            line.pop_back();

        if (line.empty())  continue;
        if (line[0] == '#') continue;   // comment / file header

        if (line[0] == '>') {
            // Start of a new array block
            flush();
            in_array   = true;
            repeat_set = false;
            continue;
        }

        if (!in_array) continue;

        bool is_indented = (line[0] == ' ' || line[0] == '\t');

        if (!repeat_set && !is_indented) {
            // First non-indented, non-header line = repeat consensus
            // Trim any trailing whitespace
            size_t end = line.find_last_not_of(" \t");
            current.repeat_sequence = (end != std::string::npos)
                                      ? line.substr(0, end + 1)
                                      : line;
            current.repeat_path = SequenceToNodePath(current.repeat_sequence, sdbg);
            repeat_set = true;
        } else if (repeat_set && is_indented) {
            // Indented line: "        REPEAT_VARIANT<TAB>SPACER"
            // The spacer is always the second tab-delimited field.
            size_t tab = line.find('\t');
            if (tab == std::string::npos) continue;  // malformed line

            std::string spacer = line.substr(tab + 1);
            // Trim any trailing whitespace from spacer
            size_t s_end = spacer.find_last_not_of(" \t\r\n");
            if (s_end != std::string::npos) spacer = spacer.substr(0, s_end + 1);
            if (spacer.empty()) continue;

            current.spacer_node_paths.push_back(
                SequenceToNodePath(spacer, sdbg));
        }
    }
    flush();

    return result;
}

std::vector<CRISPRPostProcessor::FilteredArray>
BuildFilteredArraysFromDir(const std::string& output_dir, const SDBG& sdbg) {
    namespace fs = std::filesystem;

    std::vector<CRISPRPostProcessor::FilteredArray> all;
    if (!fs::exists(output_dir) || !fs::is_directory(output_dir)) return all;

    // Collect matching files
    std::vector<fs::path> files;
    for (const auto& entry : fs::directory_iterator(output_dir)) {
        if (!entry.is_regular_file()) continue;
        const std::string name = entry.path().filename().string();
        if (name.find("CRISPR_Arrays_") != std::string::npos &&
            entry.path().extension() == ".txt") {
            files.push_back(entry.path());
        }
    }
    std::sort(files.begin(), files.end());

    for (const auto& p : files) {
        auto batch = BuildFilteredArrays(p.string(), sdbg);
        for (auto& fa : batch)
            all.push_back(std::move(fa));
    }

    return all;
}
