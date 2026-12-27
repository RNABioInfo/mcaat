#include "io/fastq_reads.h"

#include <algorithm>
#include <cstdint>
#include <exception>
#include <iostream>
#include <iterator>
#include <utility>

#include "kseq++/seqio.hpp"

namespace mcaat {

namespace {

enum class Strand { kForward, kReverse };

/// All sequences of a FASTA or FASTQ file; empty when the file cannot be read.
std::vector<std::string> ReadSequences(const std::string& file_path) {
    std::vector<std::string> sequences;
    try {
        klibpp::SeqStreamIn stream(file_path.c_str());
        for (auto& record : stream.read()) {
            sequences.push_back(std::move(record.seq));
        }
    } catch (const std::exception& e) {
        std::cerr << "Error reading file \"" << file_path << "\" sequences because: " << e.what()
                  << "\n";
    }
    return sequences;
}

/// Keeps every character that is not an upper case base.
char Complement(char base) {
    switch (base) {
        case 'A':
            return 'T';
        case 'T':
            return 'A';
        case 'C':
            return 'G';
        case 'G':
            return 'C';
        default:
            return base;
    }
}

/// The other strand, read in its own direction.
std::string ReverseComplement(const std::string& sequence) {
    std::string result(sequence.size(), '\0');
    std::transform(sequence.rbegin(), sequence.rend(), result.begin(), Complement);
    return result;
}

/// Unlike SequenceToNodePath(), this reads every unknown character as T: a read must keep one
/// node per k-mer.
uint8_t EncodeReadBase(char base) {
    switch (base) {
        case 'A':
            return 1;
        case 'C':
            return 2;
        case 'G':
            return 3;
        default:
            return 4;
    }
}

/// Node path of a read; empty when it is too short or neither starts nor ends in cycle_nodes.
NodePath MapRead(const SDBG& sdbg, const NodeSet& cycle_nodes, const std::string& sequence) {
    const size_t k = sdbg.k();
    if (sequence.size() <= 2 * k) return {};

    std::vector<uint8_t> encoded(sequence.size());
    std::transform(sequence.begin(), sequence.end(), encoded.begin(), EncodeReadBase);
    const auto node_at = [&](size_t position) {
        return sdbg.IndexBinarySearch(encoded.data() + position);
    };

    const size_t last_position = sequence.size() - k;
    if (cycle_nodes.count(node_at(0)) == 0 && cycle_nodes.count(node_at(last_position)) == 0) {
        return {};
    }

    NodePath path;
    path.reserve(last_position + 1);
    for (size_t position = 0; position <= last_position; ++position) {
        path.push_back(node_at(position));
    }
    return path;
}

/// Node paths of the reads in one file that touch cycle_nodes.
std::vector<NodePath> MapReadsOfFile(const SDBG& sdbg, const NodeSet& cycle_nodes,
                                     const std::string& file_path, Strand strand) {
    std::vector<NodePath> reads;
    for (const std::string& sequence : ReadSequences(file_path)) {
        NodePath read = MapRead(
            sdbg, cycle_nodes, strand == Strand::kReverse ? ReverseComplement(sequence) : sequence);
        if (!read.empty()) reads.push_back(std::move(read));
    }
    return reads;
}

}  // namespace

std::vector<NodePath> MapReads(const SDBG& sdbg, const std::string& fastq_file_1,
                               const std::optional<std::string>& fastq_file_2,
                               const std::vector<NodePath>& cycles) {
    NodeSet cycle_nodes;
    for (const NodePath& cycle : cycles) {
        cycle_nodes.insert(cycle.begin(), cycle.end());
    }

    std::vector<NodePath> reads = MapReadsOfFile(sdbg, cycle_nodes, fastq_file_1, Strand::kForward);
    if (fastq_file_2.has_value()) {
        std::vector<NodePath> mates =
            MapReadsOfFile(sdbg, cycle_nodes, *fastq_file_2, Strand::kReverse);
        std::move(mates.begin(), mates.end(), std::back_inserter(reads));
    }
    return reads;
}

}  // namespace mcaat
