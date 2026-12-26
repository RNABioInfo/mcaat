#include "mcaat/crispr_array/sequence_ops.h"

#include <algorithm>
#include <array>
#include <cstdlib>
#include <sstream>

#include "spoa/spoa.hpp"

namespace sequence_ops {

namespace {

constexpr int MAX_TAIL_SCAN = 40;
constexpr double TAIL_AGREE_THRESH = 0.6;
constexpr int TAIL_SUSTAIN_WINDOW = 3;
constexpr int MIN_TAIL_LEN = 5;
constexpr int MAX_TAIL_PREFIX_EDIT_DIST = 2;

}  // namespace

std::unordered_set<std::string> get_kmers(const std::string& seq, int k) {
    std::unordered_set<std::string> kmers;
    if ((int)seq.size() >= k) {
        for (size_t i = 0; i <= seq.size() - k; ++i)
            kmers.insert(seq.substr(i, k));
    }
    return kmers;
}

std::string glue_kmers(const std::string& line) {
    std::istringstream iss(line);
    std::vector<std::string> kmers;
    std::string kmer;
    while (iss >> kmer) kmers.push_back(kmer);
    if (kmers.empty()) return "";

    std::string result = kmers[0];
    for (size_t i = 1; i < kmers.size(); ++i) {
        const std::string& next = kmers[i];
        bool found = false;
        for (int k = (int)result.size(); k > 0; --k) {
            if ((int)next.size() >= k &&
                result.substr(result.size() - k) == next.substr(0, k)) {
                result += next.substr(k);
                found = true;
                break;
            }
        }
        if (!found) result += next;
    }
    return result;
}

int edit_distance(const std::string& a, const std::string& b, int max_dist) {
    int m = (int)a.size(), n = (int)b.size();
    if (std::abs(m - n) > max_dist) return max_dist + 1;

    std::vector<int> prev(n + 1), curr(n + 1);
    for (int j = 0; j <= n; ++j) prev[j] = j;

    for (int i = 1; i <= m; ++i) {
        curr[0] = i;
        int row_min = curr[0];
        for (int j = 1; j <= n; ++j) {
            int cost = (a[i-1] == b[j-1]) ? 0 : 1;
            curr[j] = std::min({prev[j] + 1, curr[j-1] + 1, prev[j-1] + cost});
            row_min = std::min(row_min, curr[j]);
        }
        if (row_min > max_dist) return max_dist + 1;
        std::swap(prev, curr);
    }
    return prev[n];
}

std::string revcomp(const std::string& s) {
    static const auto ct = [](){
        std::array<char,256> t{};
        t['A']='T'; t['T']='A'; t['C']='G'; t['G']='C';
        t['a']='T'; t['t']='A'; t['c']='G'; t['g']='C';
        t['N']='N'; t['n']='N';
        return t;
    }();
    std::string rc(s.size(), 'N');
    for (size_t i = 0; i < s.size(); ++i)
        rc[s.size()-1-i] = ct[(unsigned char)s[i]];
    return rc;
}

std::string canonical_seq(const std::string& s) {
    std::string rc = revcomp(s);
    return (s <= rc) ? s : rc;
}

std::string spoa_consensus(const std::vector<std::pair<std::string, int>>& seq_weights) {
    if (seq_weights.empty()) return "";
    if (seq_weights.size() == 1) return seq_weights[0].first;

    auto alignment_engine = spoa::AlignmentEngine::Create(
        spoa::AlignmentType::kNW, 5, -4, -8, -6);

    spoa::Graph graph;

    for (const auto& [seq, weight] : seq_weights) {
        for (int w = 0; w < weight; ++w) {
            auto alignment = alignment_engine->Align(seq, graph);
            graph.AddAlignment(alignment, seq);
        }
    }

    return graph.GenerateConsensus();
}

int detect_tail_length(const std::vector<std::string>& spacers) {
    if (spacers.size() < 2) return 0;

    int min_len = (int)spacers[0].size();
    for (const auto& s : spacers)
        min_len = std::min(min_len, (int)s.size());

    int scan_limit = std::min(MAX_TAIL_SCAN, min_len - MIN_SPACER_AFTER_TRIM);
    if (scan_limit < MIN_TAIL_LEN) return 0;

    int tail_len = 0;
    int low_streak = 0;

    for (int rpos = 0; rpos < scan_limit; ++rpos) {
        int counts[4] = {0, 0, 0, 0};
        int total = 0;
        for (const auto& s : spacers) {
            int pos = (int)s.size() - 1 - rpos;
            switch (s[pos]) {
                case 'A': counts[0]++; total++; break;
                case 'C': counts[1]++; total++; break;
                case 'G': counts[2]++; total++; break;
                case 'T': counts[3]++; total++; break;
            }
        }
        if (total == 0) break;

        int best = *std::max_element(counts, counts + 4);
        double agreement = (double)best / total;

        if (agreement >= TAIL_AGREE_THRESH) {
            low_streak = 0;
            tail_len = rpos + 1;
        } else {
            low_streak++;
            if (low_streak >= TAIL_SUSTAIN_WINDOW) break;
        }
    }

    return (tail_len >= MIN_TAIL_LEN) ? tail_len : 0;
}

bool validate_tail_matches_front(const std::string& tail, const std::string& front) {
    if (tail.empty() || front.empty()) return false;

    int check_len = std::min((int)tail.size(), (int)front.size());
    std::string tail_portion = tail.substr(tail.size() - check_len);
    std::string front_prefix = front.substr(0, check_len);

    int dist = edit_distance(tail_portion, front_prefix, MAX_TAIL_PREFIX_EDIT_DIST + 1);
    return dist <= MAX_TAIL_PREFIX_EDIT_DIST;
}

double median(std::vector<int>& vals) {
    if (vals.empty()) return 0;
    std::sort(vals.begin(), vals.end());
    int n = (int)vals.size();
    if (n % 2 == 0) return (vals[n/2 - 1] + vals[n/2]) / 2.0;
    return vals[n/2];
}

std::string freq_rotation(const std::string& s,
                          const std::unordered_map<std::string,int>& freq_map,
                          int kmer_size) {
    int n = (int)s.size();
    if (n < kmer_size) return s;
    int best_pos = 0, best_freq = 0;
    for (int i = 0; i + kmer_size <= n; ++i) {
        auto it = freq_map.find(s.substr(i, kmer_size));
        int f = (it != freq_map.end()) ? it->second : 0;
        if (f > best_freq) { best_freq = f; best_pos = i; }
    }
    if (best_pos == 0) return s;
    return s.substr(best_pos) + s.substr(0, best_pos);
}

bool is_tandem_repeat(const std::string& seq) {
    int n = (int)seq.size();
    for (int p = 2; p <= n / 2; ++p) {
        int mismatches = 0;
        for (int i = p; i < n; ++i)
            if (seq[i] != seq[i % p]) ++mismatches;
        if ((double)mismatches / n < 0.15) return true;
    }
    return false;
}

}  // namespace sequence_ops
