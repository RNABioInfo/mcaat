#include "mcaat/crispr_array/post_processing.h"

#include <algorithm>
#include <chrono>
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <unordered_set>

#include "mcaat/crispr_array/disjoint_set.h"
#include "mcaat/crispr_array/sequence_ops.h"

void PostProcessor::run_analysis() {
    const std::string input_path = settings.output_folder + "/cycles.txt";
    fs::create_directories(settings.output_folder);

    std::vector<std::string> cycles;
    if (!read_cycles(input_path, cycles)) return;

    const auto spacer_data = extract_spacers(group_by_prefix(cycles));
    if (spacer_data.empty()) {
        std::cout << "  No spacers found." << std::endl;
        return;
    }
    build_consensus_arrays(deduplicate_spacers(spacer_data));
    write_arrays(settings.output_folder);
}

bool PostProcessor::read_cycles(const std::string& input_path,
                                std::vector<std::string>& cycles) const {
    cycles.clear();
    {
        // First pass: read and glue k-mers into raw sequences
        std::vector<std::string> raw_cycles;
        {
            std::ifstream in(input_path);
            if (!in.is_open()) {
                std::cerr << "Error: Cannot open cycles file: " << input_path << std::endl;
                return false;
            }
            std::string line;
            while (std::getline(in, line)) {
                if (!line.empty()) {
                    line.erase(0, line.find_first_not_of(" \t\r\n"));
                    line.erase(line.find_last_not_of(" \t\r\n") + 1);
                    if (!line.empty()) {
                        std::string glued = sequence_ops::glue_kmers(line);
                        if (!glued.empty()) raw_cycles.push_back(glued);
                    }
                }
            }
        }

        // Build global k-mer frequency map — repeat k-mers are high-frequency.
        std::unordered_map<std::string,int> kmer_freq;
        kmer_freq.reserve(raw_cycles.size() * 4);
        for (const auto& seq : raw_cycles)
            for (int i = 0; i + GROUP_KMER_SIZE <= (int)seq.size(); ++i)
                kmer_freq[seq.substr(i, GROUP_KMER_SIZE)]++;

        cycles.reserve(raw_cycles.size());
        for (const auto& seq : raw_cycles)
            cycles.push_back(sequence_ops::freq_rotation(seq, kmer_freq, GROUP_KMER_SIZE));
    }
    std::cout << "  ▸ Loaded " << cycles.size() << " cycles" << std::endl;
    return true;
}

PostProcessor::CycleGroups PostProcessor::group_by_prefix(
    const std::vector<std::string>& cycles) const {
    std::unordered_map<std::string, std::vector<std::string>> groups;
    for (const auto& seq : cycles) {
        if ((int)seq.size() >= GROUP_KMER_SIZE)
            groups[seq.substr(0, GROUP_KMER_SIZE)].push_back(seq);
    }
    std::cout << "  ▸ Grouped into " << groups.size() << " repeat groups" << std::endl;
    return groups;
}

std::vector<PostProcessor::SpacerData> PostProcessor::extract_spacers(
    const CycleGroups& groups) const {
    std::vector<SpacerData> spacer_data;

    for (const auto& [kmer, group_cycles] : groups) {
        int t = 0;
        while (true) {
            std::unordered_set<char> chars;
            bool valid = true;
            for (const auto& c : group_cycles) {
                int pos = GROUP_KMER_SIZE + t;
                if (pos >= (int)c.size() - TAIL_KMER_SIZE) {
                    valid = false;
                    break;
                }
                chars.insert(c[pos]);
            }
            if (!valid || chars.size() != 1) break;
            ++t;
        }

        int repeat_len = GROUP_KMER_SIZE + t;

        for (const auto& c : group_cycles) {
            if ((int)c.size() > repeat_len + TAIL_KMER_SIZE) {
                std::string repeat = c.substr(0, repeat_len);
                std::string spacer = c.substr(repeat_len, c.size() - repeat_len - TAIL_KMER_SIZE);
                if ((int)spacer.size() >= settings.dna_sequence_settings.spacer_min_length &&
                    (int)spacer.size() <= settings.dna_sequence_settings.spacer_max_length) {
                    spacer_data.push_back({spacer, repeat, c});
                }
            }
        }
    }

    std::cout << "  ▸ Extracted " << spacer_data.size() << " spacers" << std::endl;
    return spacer_data;
}

PostProcessor::RepeatToSpacers PostProcessor::deduplicate_spacers(
    const std::vector<SpacerData>& spacer_data) const {
    std::unordered_map<std::string, std::vector<int>> kmer_index;
    for (size_t idx = 0; idx < spacer_data.size(); ++idx) {
        auto kmers = sequence_ops::get_kmers(spacer_data[idx].spacer, DEDUP_KMER_SIZE);
        for (const auto& km : kmers)
            kmer_index[km].push_back(static_cast<int>(idx));
    }
    std::cout << "  ▸ Index: " << kmer_index.size() << " unique " << DEDUP_KMER_SIZE << "-mers" << std::endl;

    DisjointSet sets(static_cast<int>(spacer_data.size()));

    for (const auto& [km, indices] : kmer_index) {
        for (size_t i = 1; i < indices.size(); ++i)
            sets.unite(indices[0], indices[i]);
    }

    std::unordered_map<int, std::vector<int>> clusters;
    for (size_t idx = 0; idx < spacer_data.size(); ++idx)
        clusters[sets.find(static_cast<int>(idx))].push_back(static_cast<int>(idx));

    std::cout << "  ▸ Spacer clusters: " << clusters.size() << std::endl;

    // Pick longest spacer per cluster, group by repeat
    std::map<std::string, std::vector<std::string>> repeat_to_spacers;
    for (const auto& [root, indices] : clusters) {
        int best_idx = indices[0];
        for (int idx : indices) {
            if (spacer_data[idx].spacer.size() > spacer_data[best_idx].spacer.size())
                best_idx = idx;
        }
        const auto& sd = spacer_data[best_idx];
        repeat_to_spacers[sd.repeat].push_back(sd.spacer);
    }

    // Remove singletons
    for (auto it = repeat_to_spacers.begin(); it != repeat_to_spacers.end(); ) {
        if (it->second.size() < 2)
            it = repeat_to_spacers.erase(it);
        else
            ++it;
    }

    std::cout << "  ▸ Arrays before merge: " << repeat_to_spacers.size() << std::endl;
    return repeat_to_spacers;
}

void PostProcessor::build_consensus_arrays(const RepeatToSpacers& repeat_to_spacers) {
    consensus_arrays.clear();
    crispr_arrays.clear();

    for (const auto& [rep, spacers_list] : repeat_to_spacers) {
        std::vector<std::pair<std::string, int>> weighted_repeats;
        std::vector<std::pair<std::string, std::string>> merged_entries;

        weighted_repeats.emplace_back(rep, (int)spacers_list.size());
        for (const auto& sp : spacers_list)
            merged_entries.emplace_back(rep, sp);

        if (merged_entries.size() < 2) continue;

        // --- Front consensus via SPOA ---
        std::string front_consensus = sequence_ops::spoa_consensus(weighted_repeats);

        // --- Tail detection + validation ---
        std::vector<std::string> all_spacers;
        for (const auto& [rv, sp] : merged_entries)
            all_spacers.push_back(sp);

        int tail_len = sequence_ops::detect_tail_length(all_spacers);
        std::string tail_consensus;
        bool tail_valid = false;

        if (tail_len > 0) {
            // Extract tail portions, SPOA consensus
            std::vector<std::pair<std::string, int>> tail_seqs;
            for (const auto& sp : all_spacers) {
                std::string tail = sp.substr(sp.size() - tail_len);
                tail_seqs.emplace_back(tail, 1);
            }
            tail_consensus = sequence_ops::spoa_consensus(tail_seqs);

            // VALIDATE: tail must match a prefix of front_consensus
            tail_valid = sequence_ops::validate_tail_matches_front(tail_consensus, front_consensus);

            if (tail_valid) {
                // Trim tail from spacers
                std::vector<std::pair<std::string, std::string>> trimmed_entries;
                for (const auto& [rv, sp] : merged_entries) {
                    int trim = std::min(tail_len, (int)sp.size() - sequence_ops::MIN_SPACER_AFTER_TRIM);
                    if (trim > 0) {
                        std::string trimmed = sp.substr(0, sp.size() - trim);
                        if ((int)trimmed.size() >= sequence_ops::MIN_SPACER_AFTER_TRIM) {
                            trimmed_entries.emplace_back(rv, trimmed);
                            continue;
                        }
                    }
                    trimmed_entries.push_back({rv, sp});
                }
                merged_entries = std::move(trimmed_entries);
            } else {
                tail_consensus.clear();
            }
        }

        if (merged_entries.size() < 2) continue;

        // Full consensus = tail_consensus + front_consensus
        std::string full_consensus = tail_consensus + front_consensus;

        // --- Sanity filter: repeat length ---
        if ((int)full_consensus.size() > settings.dna_sequence_settings.repeat_max_length ||
            (int)full_consensus.size() < settings.dna_sequence_settings.repeat_min_length) {
            std::cout << "  [filtered] repeat len=" << full_consensus.size()
                      << "bp (allowed " << settings.dna_sequence_settings.repeat_min_length
                      << "–" << settings.dna_sequence_settings.repeat_max_length << "): "
                      << full_consensus.substr(0, 30) << "\n";
            continue;
        }
        // --- Sanity filter: median spacer / repeat ratio ---
        std::vector<int> spacer_lens;
        for (const auto& [rv, sp] : merged_entries)
            spacer_lens.push_back((int)sp.size());

        double med_spacer = sequence_ops::median(spacer_lens);
        double ratio = med_spacer / (double)full_consensus.size();
        if (ratio < MIN_MEDIAN_SPACER_REPEAT_RATIO) {
            std::cout << "  [filtered] spacer/repeat ratio="
                      << std::defaultfloat << std::setprecision(4) << ratio
                      << " (min " << MIN_MEDIAN_SPACER_REPEAT_RATIO << "): "
                      << full_consensus.substr(0, 30) << "\n";
            continue;
        }

        // Deduplicate spacers within this array
        {
            std::unordered_set<std::string> seen_sp;
            std::vector<std::pair<std::string, std::string>> deduped;
            for (const auto& entry : merged_entries)
                if (seen_sp.insert(entry.second).second)
                    deduped.push_back(entry);
            merged_entries = std::move(deduped);
        }

        consensus_arrays.push_back({full_consensus, merged_entries});

        std::vector<std::string> spacers;
        for (const auto& [rv, sp] : merged_entries)
            spacers.push_back(sp);
        crispr_arrays[full_consensus] = spacers;
    }
}

void PostProcessor::write_arrays(const std::string& output_dir) const {
    // Generate timestamp string for file header
    auto now = std::chrono::system_clock::now();
    auto now_t = std::chrono::system_clock::to_time_t(now);
    std::ostringstream ts;
    ts << std::put_time(std::localtime(&now_t), "%Y-%m-%d %H:%M:%S");
    std::string timestamp_str = ts.str();

    int total_spacers_final = 0;
    for (const auto& arr : consensus_arrays)
        total_spacers_final += (int)arr.entries.size();

    int file_index = 1;
    int current_lines = 0;
    std::ofstream out;

    auto open_new_file = [&]() {
        if (out.is_open()) out.close();
        std::string filename = output_dir + "/CRISPR_Arrays_" +
                               std::to_string(file_index) + ".txt";
        out.open(filename);
        ++file_index;
        current_lines = 0;
        // Write file header
        out << "# MCAAT — CRISPR Array Output\n";
        out << "# Generated : " << timestamp_str << "\n";
        out << "# Arrays    : " << consensus_arrays.size() << "\n";
        out << "# Spacers   : " << total_spacers_final << "\n\n";
        std::cout << "  ▸ Writing " << filename << std::endl;
    };

    open_new_file();

    int array_num = 0;
    for (const auto& arr : consensus_arrays) {
        ++array_num;
        int lines_needed = 2 + (int)arr.entries.size() + 1;
        if (current_lines + lines_needed > MAX_LINES_PER_FILE && current_lines > 0)
            open_new_file();

        out << ">Array_" << array_num << "  spacers=" << arr.entries.size() << "\n";
        out << arr.consensus << "\n";
        current_lines += 2;

        for (const auto& [repeat_var, spacer] : arr.entries) {
            const std::string& rv = (repeat_var == arr.consensus)
                ? std::string(arr.consensus.size(), '-')
                : repeat_var;
            out << "        " << rv << "\t" << spacer << "\n";
            ++current_lines;
        }

        out << "\n";
        ++current_lines;
    }

    if (out.is_open()) out.close();

    int total_spacers = 0;
    for (const auto& arr : consensus_arrays)
        total_spacers += (int)arr.entries.size();

    std::cout << "  ▸ Arrays: " << consensus_arrays.size()
              << "   Spacers: " << total_spacers
              << "   Files: " << (file_index - 1) << std::endl;
}
