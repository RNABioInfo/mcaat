#include "crispr_arrays/array_builder.h"

#include <algorithm>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <iterator>
#include <unordered_set>
#include <utility>

#include "crispr_arrays/array_writer.h"
#include "crispr_arrays/cycle_finder.h"
#include "crispr_arrays/disjoint_set.h"
#include "crispr_arrays/sequence_ops.h"
#include "graph/graph_types.h"

namespace mcaat {

namespace fs = std::filesystem;

namespace {

/// The last bases of a glued cycle repeat its start, because consecutive k-mers overlap.
constexpr size_t kCycleOverlap = kKmerSize - 1;

constexpr size_t kMinSpacersPerArray = 2;
constexpr double kMinSpacerRepeatRatio = 0.5;
constexpr size_t kLoggedRepeatLength = 30;

/// K-mers of the repeat occur in every cycle of an array, so they are the most frequent ones.
KmerCounts CountKmers(const std::vector<std::string>& sequences) {
    KmerCounts counts;
    for (const std::string& sequence : sequences) {
        for (size_t i = 0; i + kKmerSize <= sequence.size(); ++i) {
            ++counts[sequence.substr(i, kKmerSize)];
        }
    }
    return counts;
}

/// Length of the start that all cycles of a group share. Ends before the overlap.
size_t SharedRepeatLength(const std::vector<std::string>& cycles) {
    size_t length = kKmerSize;
    const auto agrees = [&](const std::string& cycle) {
        return length + kCycleOverlap < cycle.size() && cycle[length] == cycles.front()[length];
    };
    while (std::all_of(cycles.begin(), cycles.end(), agrees)) {
        ++length;
    }
    return length;
}

/// Keeps the first of equal sequences.
void RemoveDuplicates(std::vector<std::string>& sequences) {
    std::unordered_set<std::string> seen;
    sequences.erase(
        std::remove_if(sequences.begin(), sequences.end(),
                       [&](const std::string& sequence) { return !seen.insert(sequence).second; }),
        sequences.end());
}

double MedianLength(const std::vector<std::string>& sequences) {
    std::vector<int> lengths;
    for (const std::string& sequence : sequences) {
        lengths.push_back(static_cast<int>(sequence.size()));
    }
    return Median(std::move(lengths));
}

}  // namespace

std::vector<CrisprArray> ArrayBuilder::Run() const {
    fs::create_directories(settings_.output_folder);
    const std::optional<std::vector<std::string>> cycles =
        ReadCycles(settings_.output_folder + "/" + kCyclesFileName);
    if (!cycles) return {};

    const std::vector<Spacer> spacers = ExtractSpacers(GroupByFirstKmer(*cycles));
    if (spacers.empty()) {
        std::cout << "  No spacers found." << std::endl;
        return {};
    }

    std::vector<CrisprArray> arrays;
    for (const auto& [repeat, sequences] : MergeSimilarSpacers(spacers)) {
        CrisprArray array = BuildArray(repeat, sequences);
        if (!HasPlausibleSize(array)) continue;
        RemoveDuplicates(array.spacers);
        arrays.push_back(std::move(array));
    }
    WriteArrays(arrays, settings_.output_folder);
    return arrays;
}

/// Returns the cycles as sequences that start with their most frequent k-mer.
std::optional<std::vector<std::string>> ArrayBuilder::ReadCycles(const std::string& path) const {
    std::ifstream in(path);
    if (!in) {
        std::cerr << "Error: Cannot open cycles file: " << path << "\n";
        return std::nullopt;
    }
    std::vector<std::string> cycles;
    std::string line;
    while (std::getline(in, line)) {
        std::string cycle = GlueKmers(line);
        if (!cycle.empty()) cycles.push_back(std::move(cycle));
    }

    const KmerCounts counts = CountKmers(cycles);
    for (std::string& cycle : cycles) {
        cycle = RotateToMostFrequentKmer(cycle, counts, kKmerSize);
    }
    std::cout << "  ▸ Loaded " << cycles.size() << " cycles" << std::endl;
    return cycles;
}

ArrayBuilder::CycleGroups ArrayBuilder::GroupByFirstKmer(
    const std::vector<std::string>& cycles) const {
    CycleGroups groups;
    for (const std::string& cycle : cycles) {
        if (cycle.size() >= kKmerSize) groups[cycle.substr(0, kKmerSize)].push_back(cycle);
    }
    std::cout << "  ▸ Grouped into " << groups.size() << " repeat groups" << std::endl;
    return groups;
}

std::vector<ArrayBuilder::Spacer> ArrayBuilder::ExtractSpacers(const CycleGroups& groups) const {
    const int min_length = settings_.dna_sequence_settings.spacer_min_length;
    const int max_length = settings_.dna_sequence_settings.spacer_max_length;

    std::vector<Spacer> spacers;
    for (const auto& [kmer, cycles] : groups) {
        const size_t repeat_length = SharedRepeatLength(cycles);
        for (const std::string& cycle : cycles) {
            if (cycle.size() <= repeat_length + kCycleOverlap) continue;
            const size_t length = cycle.size() - repeat_length - kCycleOverlap;
            if (static_cast<int>(length) < min_length || static_cast<int>(length) > max_length) {
                continue;
            }
            spacers.push_back(
                {cycle.substr(repeat_length, length), cycle.substr(0, repeat_length)});
        }
    }
    std::cout << "  ▸ Extracted " << spacers.size() << " spacers" << std::endl;
    return spacers;
}

/// Spacers that share a k-mer are versions of one spacer. Keeps the longest of them.
/// Drops repeats with a single spacer.
ArrayBuilder::SpacersByRepeat ArrayBuilder::MergeSimilarSpacers(
    const std::vector<Spacer>& spacers) const {
    std::unordered_map<std::string, std::vector<int>> spacers_by_kmer;
    for (size_t i = 0; i < spacers.size(); ++i) {
        for (const std::string& kmer : DistinctKmers(spacers[i].sequence, kKmerSize)) {
            spacers_by_kmer[kmer].push_back(static_cast<int>(i));
        }
    }
    std::cout << "  ▸ Index: " << spacers_by_kmer.size() << " unique " << kKmerSize << "-mers"
              << std::endl;

    DisjointSet versions(static_cast<int>(spacers.size()));
    for (const auto& [kmer, indices] : spacers_by_kmer) {
        for (const int index : indices) {
            versions.Unite(indices.front(), index);
        }
    }

    std::unordered_map<int, std::vector<int>> clusters;
    for (int i = 0; i < static_cast<int>(spacers.size()); ++i) {
        clusters[versions.Find(i)].push_back(i);
    }
    std::cout << "  ▸ Spacer clusters: " << clusters.size() << std::endl;

    SpacersByRepeat spacers_by_repeat;
    for (const auto& [root, indices] : clusters) {
        const int longest = *std::max_element(indices.begin(), indices.end(), [&](int a, int b) {
            return spacers[a].sequence.size() < spacers[b].sequence.size();
        });
        spacers_by_repeat[spacers[longest].repeat].push_back(spacers[longest].sequence);
    }
    for (auto entry = spacers_by_repeat.begin(); entry != spacers_by_repeat.end();) {
        entry = entry->second.size() < kMinSpacersPerArray ? spacers_by_repeat.erase(entry)
                                                           : std::next(entry);
    }
    std::cout << "  ▸ Arrays before filtering: " << spacers_by_repeat.size() << std::endl;
    return spacers_by_repeat;
}

/// Cycles can start inside the repeat. The missing start is then at the end of all spacers
/// and is moved from there to the repeat.
CrisprArray ArrayBuilder::BuildArray(const std::string& repeat,
                                     std::vector<std::string> spacers) const {
    const size_t tail_length = DetectTailLength(spacers);
    if (tail_length == 0) return {repeat, repeat, std::move(spacers)};

    std::vector<std::string> tails;
    for (const std::string& spacer : spacers) {
        tails.push_back(spacer.substr(spacer.size() - tail_length));
    }
    const std::string tail = SpoaConsensus(tails);
    if (!TailMatchesFront(tail, repeat)) return {repeat, repeat, std::move(spacers)};

    for (std::string& spacer : spacers) {
        if (spacer.size() > kMinSpacerAfterTrim) {
            spacer.resize(std::max(spacer.size() - tail_length, kMinSpacerAfterTrim));
        }
    }
    return {tail + repeat, repeat, std::move(spacers)};
}

bool ArrayBuilder::HasPlausibleSize(const CrisprArray& array) const {
    const int min_length = settings_.dna_sequence_settings.repeat_min_length;
    const int max_length = settings_.dna_sequence_settings.repeat_max_length;
    const int repeat_length = static_cast<int>(array.consensus.size());
    const std::string logged_repeat = array.consensus.substr(0, kLoggedRepeatLength);
    if (repeat_length > max_length || repeat_length < min_length) {
        std::cout << "  [filtered] repeat len=" << repeat_length << "bp (allowed " << min_length
                  << "–" << max_length << "): " << logged_repeat << "\n";
        return false;
    }

    const double ratio = MedianLength(array.spacers) / repeat_length;
    if (ratio < kMinSpacerRepeatRatio) {
        std::cout << "  [filtered] spacer/repeat ratio=" << std::defaultfloat
                  << std::setprecision(4) << ratio << " (min " << kMinSpacerRepeatRatio
                  << "): " << logged_repeat << "\n";
        return false;
    }
    return true;
}

}  // namespace mcaat
