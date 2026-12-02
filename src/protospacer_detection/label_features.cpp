#include "protospacer_detection/label_features.h"

#include <algorithm>
#include <iomanip>
#include <limits>
#include <sstream>
#include <stdexcept>

namespace mcaat::proto {
namespace {

constexpr uint64_t missing = std::numeric_limits<uint64_t>::max();

bool dna(const std::string &sequence) {
    return !sequence.empty() && std::all_of(sequence.begin(), sequence.end(), [](char c) {
               return c == 'A' || c == 'C' || c == 'G' || c == 'T';
           });
}

// ── A reader for the label file ───────────────────────────────────────────────
//
// The file is written by the labelling pipeline, so the shapes it can hold are
// known. This covers the whole of JSON except exponents, which the file never
// carries, and keeps the module free of a dependency.
class Json {
  public:
    enum class Kind { Null, Bool, Number, String, Array, Object };

    Kind kind = Kind::Null;
    bool boolean = false;
    double number = 0;
    std::string text;
    std::vector<Json> items;
    std::vector<std::pair<std::string, Json>> fields;

    const Json *find(const std::string &name) const {
        for (const auto &f : fields)
            if (f.first == name)
                return &f.second;
        return nullptr;
    }
    std::string string_or(const std::string &name, const std::string &fallback = {}) const {
        const Json *j = find(name);
        return j && j->kind == Kind::String ? j->text : fallback;
    }
    size_t number_or(const std::string &name, size_t fallback = 0) const {
        const Json *j = find(name);
        return j && j->kind == Kind::Number ? size_t(j->number) : fallback;
    }

    static Json parse(const std::string &source) {
        size_t at = 0;
        Json value = parse_value(source, at);
        skip(source, at);
        return value;
    }

  private:
    static void skip(const std::string &s, size_t &at) {
        while (at < s.size() && (s[at] == ' ' || s[at] == '\t' || s[at] == '\n' || s[at] == '\r'))
            ++at;
    }
    [[noreturn]] static void fail(size_t at, const std::string &what) {
        throw std::runtime_error("label file: " + what + " at byte " + std::to_string(at));
    }
    static void expect(const std::string &s, size_t &at, char c) {
        skip(s, at);
        if (at >= s.size() || s[at] != c)
            fail(at, std::string("expected ") + c);
        ++at;
    }
    static std::string parse_string(const std::string &s, size_t &at) {
        expect(s, at, '"');
        std::string out;
        while (at < s.size() && s[at] != '"') {
            if (s[at] == '\\') {
                if (++at >= s.size())
                    fail(at, "truncated escape");
                switch (s[at]) {
                case 'n': out += '\n'; break;
                case 't': out += '\t'; break;
                case 'r': out += '\r'; break;
                case 'b': out += '\b'; break;
                case 'f': out += '\f'; break;
                case 'u': {
                    if (at + 4 >= s.size())
                        fail(at, "truncated \\u escape");
                    unsigned code = std::stoul(s.substr(at + 1, 4), nullptr, 16);
                    at += 4;
                    if (code < 0x80) {
                        out += char(code);
                    } else if (code < 0x800) {
                        out += char(0xC0 | (code >> 6));
                        out += char(0x80 | (code & 0x3F));
                    } else {
                        out += char(0xE0 | (code >> 12));
                        out += char(0x80 | ((code >> 6) & 0x3F));
                        out += char(0x80 | (code & 0x3F));
                    }
                    break;
                }
                default: out += s[at];
                }
            } else {
                out += s[at];
            }
            ++at;
        }
        if (at >= s.size())
            fail(at, "unterminated string");
        ++at;
        return out;
    }
    static Json parse_value(const std::string &s, size_t &at) {
        skip(s, at);
        if (at >= s.size())
            fail(at, "no value");
        Json value;
        if (s[at] == '{') {
            ++at;
            value.kind = Kind::Object;
            skip(s, at);
            if (at < s.size() && s[at] == '}') {
                ++at;
                return value;
            }
            while (true) {
                skip(s, at);
                std::string name = parse_string(s, at);
                expect(s, at, ':');
                value.fields.emplace_back(std::move(name), parse_value(s, at));
                skip(s, at);
                if (at < s.size() && s[at] == ',') {
                    ++at;
                    continue;
                }
                expect(s, at, '}');
                return value;
            }
        }
        if (s[at] == '[') {
            ++at;
            value.kind = Kind::Array;
            skip(s, at);
            if (at < s.size() && s[at] == ']') {
                ++at;
                return value;
            }
            while (true) {
                value.items.push_back(parse_value(s, at));
                skip(s, at);
                if (at < s.size() && s[at] == ',') {
                    ++at;
                    continue;
                }
                expect(s, at, ']');
                return value;
            }
        }
        if (s[at] == '"') {
            value.kind = Kind::String;
            value.text = parse_string(s, at);
            return value;
        }
        if (s.compare(at, 4, "true") == 0) {
            at += 4;
            value.kind = Kind::Bool;
            value.boolean = true;
            return value;
        }
        if (s.compare(at, 5, "false") == 0) {
            at += 5;
            value.kind = Kind::Bool;
            value.boolean = false;
            return value;
        }
        if (s.compare(at, 4, "null") == 0) {
            at += 4;
            value.kind = Kind::Null;
            return value;
        }
        size_t begin = at;
        if (at < s.size() && (s[at] == '-' || s[at] == '+'))
            ++at;
        while (at < s.size() && (std::isdigit(static_cast<unsigned char>(s[at])) || s[at] == '.' ||
                                 s[at] == 'e' || s[at] == 'E' || s[at] == '-' || s[at] == '+'))
            ++at;
        if (begin == at)
            fail(at, "unrecognised value");
        value.kind = Kind::Number;
        value.number = std::stod(s.substr(begin, at - begin));
        return value;
    }
};

std::string tsv(double value) {
    std::ostringstream out;
    if (value == std::floor(value) && std::fabs(value) < 1e15)
        out << std::setprecision(0) << std::fixed << value;
    else
        out << std::setprecision(6) << value;
    return out.str();
}

} // namespace

std::string table_number(double value) { return tsv(value); }

// ── Class 1 ──────────────────────────────────────────────────────────────────

const std::vector<LabelEntry> LabelReader::empty_{};

LabelReader::LabelReader(const std::filesystem::path &file) {
    std::ifstream in(file, std::ios::binary);
    if (!in)
        throw std::runtime_error("cannot open label file " + file.string());
    std::string source((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    Json root = Json::parse(source);
    if (root.kind != Json::Kind::Object)
        throw std::runtime_error("label file is not a JSON object: " + file.string());

    for (const auto &[name, body] : root.fields) {
        if (name == "_meta") {
            for (const auto &[field, value] : body.fields)
                if (value.kind == Json::Kind::String)
                    meta_[field] = value.text;
                else if (value.kind == Json::Kind::Number)
                    meta_[field] = tsv(value.number);
            continue;
        }
        if (!name.empty() && name.front() == '_')
            continue; // _index and anything else reserved
        if (body.kind != Json::Kind::Object)
            continue;
        auto &bucket = by_dataset_[name];
        for (const auto &[spacer_key, flanks] : body.fields) {
            if (flanks.kind != Json::Kind::Array)
                continue;
            for (const auto &item : flanks.items) {
                if (item.kind != Json::Kind::Object)
                    continue;
                LabelEntry entry;
                entry.spacer_key = spacer_key;
                entry.id = item.string_or("label");
                entry.left = item.string_or("left");
                entry.spacer = item.string_or("spacer");
                entry.right = item.string_or("right");
                entry.record = item.string_or("record");
                entry.strand = item.string_or("strand");
                if (const Json *region = item.find("region");
                    region && region->kind == Json::Kind::Array && region->items.size() == 2) {
                    entry.region_begin = size_t(region->items[0].number);
                    entry.region_end = size_t(region->items[1].number);
                }
                if (const Json *arrays = item.find("arrays");
                    arrays && arrays->kind == Json::Kind::Array)
                    for (const auto &a : arrays->items)
                        if (a.kind == Json::Kind::String)
                            entry.arrays.push_back(a.text);
                if (entry.spacer.empty())
                    continue;
                bucket.push_back(std::move(entry));
            }
        }
    }
}

bool LabelReader::has(const std::string &dataset) const {
    return by_dataset_.count(dataset) != 0;
}

const std::vector<LabelEntry> &LabelReader::entries(const std::string &dataset) const {
    auto it = by_dataset_.find(dataset);
    return it == by_dataset_.end() ? empty_ : it->second;
}

std::vector<std::string> LabelReader::datasets() const {
    std::vector<std::string> names;
    names.reserve(by_dataset_.size());
    for (const auto &[name, entries] : by_dataset_)
        names.push_back(name);
    return names;
}

size_t LabelReader::size() const {
    size_t n = 0;
    for (const auto &[name, entries] : by_dataset_)
        n += entries.size();
    return n;
}

// ── Class 2 ──────────────────────────────────────────────────────────────────

void TopologyFeatures::Stats::add(const Stats &other) {
    entries += other.entries;
    mapped += other.mapped;
    unmapped += other.unmapped;
    anchors += other.anchors;
    reanchors += other.reanchors;
    steps += other.steps;
    branches += other.branches;
    positives += other.positives;
    negatives += other.negatives;
    branches_skipped += other.branches_skipped;
    sides_mapped += other.sides_mapped;
    sides_empty += other.sides_empty;
}

TopologyFeatures::TopologyFeatures(const SDBG &graph) : graph_(graph), k_(size_t(graph.k())) {}

TopologyFeatures::TopologyFeatures(const SDBG &graph, Options options)
    : graph_(graph), options_(options), k_(size_t(graph.k())) {}

std::string TopologyFeatures::label(uint64_t node) const {
    if (node >= graph_.size())
        return {};
    std::vector<uint8_t> encoded(k_);
    graph_.GetLabel(node, encoded.data());
    std::string s;
    for (auto c : encoded) {
        if (c < 1 || c > 4)
            return {};
        s += "ACGT"[c - 1];
    }
    return s;
}

uint64_t TopologyFeatures::find_node(const std::string &word) const {
    if (word.size() != k_ || !dna(word))
        return missing;
    std::vector<uint8_t> encoded;
    encoded.reserve(word.size());
    for (char c : word)
        encoded.push_back(uint8_t(std::string("ACGT").find(c) + 1));
    uint64_t n = graph_.IndexBinarySearch(encoded.data());
    return n != missing && label(n) == word ? n : missing;
}

std::vector<TopologyFeatures::Neighbor> TopologyFeatures::neighbors(uint64_t node, bool backwards) const {
    std::vector<Neighbor> node_neighbors;
    if (node >= graph_.size())
        return node_neighbors;
    auto add = [&](uint64_t edge, uint64_t to) {
        auto c = graph_.GetW(edge);
        if (c > 4)
            c -= 4;
        if (c >= 1 && c <= 4 && graph_.IsValidEdge(edge))
            node_neighbors.push_back({to, edge, double(graph_.EdgeMultiplicity(edge))});
    };
    if (!backwards) {
        uint64_t e = node;
        do {
            auto c = graph_.GetW(e);
            if (c > 4)
                c -= 4;
            if (c >= 1 && c <= 4 && graph_.IsValidEdge(e))
                add(e, graph_.Forward(e));
            --e;
        } while (e != missing && !graph_.IsLastOrTip(e));
    } else {
        uint64_t first = graph_.Backward(node);
        if (first >= graph_.size())
            return node_neighbors;
        auto c = graph_.GetW(first);
        unsigned ends = graph_.IsLastOrTip(first);
        add(first, uint64_t(graph_.GetLastIndex(first)));
        for (uint64_t e = first + 1; ends < 5 && e < graph_.size(); ++e) {
            ends += graph_.IsLastOrTip(e);
            auto w = graph_.GetW(e);
            if (w == c)
                break;
            if (w == c + 4)
                add(e, uint64_t(graph_.GetLastIndex(e)));
        }
    }
    std::sort(node_neighbors.begin(), node_neighbors.end(), [](const Neighbor &a, const Neighbor &b) { return a.node < b.node; });
    return node_neighbors;
}

char TopologyFeatures::added_base(const Neighbor &arc, bool backwards) const {
    if (backwards) {
        auto s = label(arc.node);
        return s.empty() ? 'N' : s.front();
    }
    auto c = graph_.GetW(arc.edge);
    if (c > 4)
        c -= 4;
    return c >= 1 && c <= 4 ? "ACGT"[c - 1] : 'N';
}

// Everything reachable ahead of a branch, one column per step, starting from
// its neighbours. A node carries one mark for each neighbour it can be reached
// from in exactly that many steps, so the two arms of a bubble meet in one node
// that carries both marks. Only the current column is held: the next one is
// every node one step on from it, a node reached twice kept once with the
// counts into it added up. A column holds at most column_limit nodes; when more
// are reached, the column_limit with the highest count into them are kept, the
// lower node first on equal counts, and the rest are not followed further.
//
// Given a probe, the table is also read against the reference. A neighbour
// reaches the reference at the first column whose part for that neighbour holds
// the node spelling a position ahead, at most hit_window positions from the
// column, so an arm a few bases longer or shorter than the reference still
// counts. A node a full column leaves out is still checked, so the limit cannot
// hide the reference from the label.
std::vector<TopologyFeatures::Ahead> TopologyFeatures::ahead(const std::vector<Neighbor> &start,
                                                             bool backwards,
                                                             const Probe *probe) const {
    const size_t n = start.size();
    std::vector<Ahead> out(n);
    const size_t position = probe ? probe->position : 0;
    // The positions ahead that the reference spells.
    const size_t spelled = !probe ? 0 : backwards ? position : probe->region_size - k_ - position;

    // For each neighbour, the first column at which its part of the table
    // reaches the reference, and the position it reaches there.
    std::vector<size_t> first_column(n, 0), first_position(n, 0);
    const auto check = [&](uint64_t node, unsigned marks, size_t c) {
        if (!probe)
            return;
        const auto spelt = probe->reference->find(node);
        if (spelt == probe->reference->end())
            return;
        for (size_t q : spelt->second) {
            const long offset = backwards ? long(position) - long(q) : long(q) - long(position);
            const long apart = offset > long(c) ? offset - long(c) : long(c) - offset;
            if (offset < 1 || size_t(offset) > spelled || size_t(apart) > options_.hit_window)
                continue;
            for (size_t i = 0; i < n; ++i) {
                if (!(marks & (1u << i)))
                    continue;
                if (first_column[i] == 0 || c < first_column[i] ||
                    (c == first_column[i] && size_t(offset) < first_position[i])) {
                    first_column[i] = c;
                    first_position[i] = size_t(offset);
                }
            }
        }
    };

    struct Entry {
        uint64_t node;
        unsigned marks;
        double count;
    };
    std::vector<Entry> column, next;
    std::unordered_map<uint64_t, size_t> where;
    for (size_t i = 0; i < n; ++i)
        column.push_back({start[i].node, 1u << i, start[i].count});

    bool full = false;
    std::vector<size_t> nodes(n);
    std::vector<double> total(n);
    for (size_t c = 1; c <= options_.depth && !column.empty(); ++c) {
        std::fill(nodes.begin(), nodes.end(), size_t(0));
        std::fill(total.begin(), total.end(), 0.);
        for (const auto &e : column) {
            const bool shared = (e.marks & (e.marks - 1)) != 0;
            for (size_t i = 0; i < n; ++i) {
                if (!(e.marks & (1u << i)))
                    continue;
                ++nodes[i];
                total[i] += e.count;
                if (shared && out[i].merge_depth == 0)
                    out[i].merge_depth = c;
            }
            check(e.node, e.marks, c);
        }
        for (size_t i = 0; i < n; ++i) {
            if (!nodes[i])
                continue;
            Ahead &a = out[i];
            a.count_min = a.reach ? std::min(a.count_min, total[i]) : total[i];
            a.count_max = std::max(a.count_max, total[i]);
            a.nodes_max = std::max(a.nodes_max, nodes[i]);
            a.reach = c;
        }
        if (c == options_.depth)
            break;

        next.clear();
        where.clear();
        for (const auto &e : column)
            for (const auto &a : neighbors(e.node, backwards)) {
                const auto found = where.find(a.node);
                if (found != where.end()) {
                    next[found->second].marks |= e.marks;
                    next[found->second].count += a.count;
                } else {
                    where.emplace(a.node, next.size());
                    next.push_back({a.node, e.marks, a.count});
                }
            }
        if (next.size() > options_.column_limit) {
            const auto higher = [](const Entry &a, const Entry &b) {
                return a.count != b.count ? a.count > b.count : a.node < b.node;
            };
            std::nth_element(next.begin(), next.begin() + long(options_.column_limit), next.end(),
                             higher);
            for (size_t j = options_.column_limit; j < next.size(); ++j)
                check(next[j].node, next[j].marks, c + 1);
            next.resize(options_.column_limit);
            full = true;
        }
        column.swap(next);
    }

    const size_t window = std::min(options_.label_window, spelled);
    for (size_t i = 0; i < n; ++i) {
        Ahead &a = out[i];
        a.limit = full;
        if (!probe)
            continue;
        a.window = window;
        a.from = first_position[i];
        a.positions = a.from >= 1 && a.from <= window ? window - a.from + 1 : 0;
    }
    return out;
}

std::vector<BranchFeature> TopologyFeatures::describe(const std::vector<Neighbor> &node_neighbors,
                                                      bool backwards, double previous,
                                                      const Probe *probe, bool with_table) const {
    std::vector<BranchFeature> rows;
    if (node_neighbors.empty())
        return rows;
    // What the branch node shows, once for all its neighbours.
    double total = 0., lowest = node_neighbors.front().count, highest = lowest;
    for (const auto &a : node_neighbors) {
        total += a.count;
        lowest = std::min(lowest, a.count);
        highest = std::max(highest, a.count);
    }
    const auto table = with_table || probe ? ahead(node_neighbors, backwards, probe)
                                           : std::vector<Ahead>(node_neighbors.size());
    rows.reserve(node_neighbors.size());
    for (size_t i = 0; i < node_neighbors.size(); ++i) {
        const auto &a = node_neighbors[i];
        BranchFeature f;
        f.backwards = backwards;
        f.node = a.node;
        f.edge = a.edge;

        f.multiplicity = a.count;
        f.multiplicity_proportion = total > 0. ? a.count / total : 0.;
        f.previous_over_current = previous > 0. && a.count > 0. ? previous / a.count : 0.;
        f.in_degree = neighbors(a.node, !backwards).size();
        f.out_degree = neighbors(a.node, backwards).size();
        f.branch_min = lowest;
        f.branch_max = highest;
        f.branch_max_over_min = lowest > 0. ? highest / lowest : 0.;

        const Ahead &t = table[i];
        f.ahead_reach = t.reach;
        f.ahead_nodes_max = t.nodes_max;
        f.ahead_count_min = t.count_min;
        f.ahead_count_max = t.count_max;
        f.ahead_count_max_over_min = t.count_min > 0. ? t.count_max / t.count_min : 0.;
        f.ahead_merge_depth = t.merge_depth;
        f.ahead_limit = t.limit ? 1 : 0;
        if (probe) {
            f.covered_window = t.window;
            f.covered_from = t.from;
            f.covered_positions = t.positions;
            f.covered = t.window ? double(t.positions) / double(t.window) : 0.;
            f.covered_flag = f.covered > options_.covered_threshold ? 1 : 0;
        }
        rows.push_back(std::move(f));
    }
    return rows;
}

std::vector<BranchFeature> TopologyFeatures::branch(const std::vector<Neighbor> &node_neighbors,
                                                    bool backwards, double previous,
                                                    bool table) const {
    return describe(node_neighbors, backwards, previous, nullptr, table);
}

void TopologyFeatures::walk(const std::string &dataset, const LabelEntry &entry,
                            const std::string &region, const Reference &reference, size_t start,
                            bool backwards, std::vector<BranchFeature> &out,
                            std::vector<WalkStep> *steps) {
    if (region.size() < k_)
        return;

    // Anchor on the first k-mer of the region that the graph holds, starting
    // at the spacer boundary and moving outward.
    //
    // The whole flank is scanned. The reference region is a different strain's
    // sequence, so stretches of it are absent from this sample's graph; where
    // the walk loses the path it keeps moving outward one base at a time and
    // picks the path up again at the next k-mer the graph holds. Divergence
    // therefore costs the labels inside the diverged stretch and nothing more.
    size_t position = start;
    uint64_t node = missing;
    size_t walked = 0, acquired = 0, stretch = 0;
    // The count on the edge the walk arrived on. A node found by lookup was not
    // reached along an edge, so the first node of every stretch has none.
    double previous = 0.;

    const auto in_range = [&](size_t at) { return at + k_ <= region.size(); };
    const auto advance = [&](size_t &at) {
        if (backwards) {
            if (at == 0)
                return false;
            --at;
            return true;
        }
        ++at;
        return in_range(at);
    };

    while (in_range(position)) {
        if (node == missing) {
            node = find_node(region.substr(position, k_));
            if (node == missing) {
                if (!advance(position))
                    break;
                continue;
            }
            previous = 0.;
            if (acquired++ == 0) {
                ++stats_.anchors;
                ++stats_.sides_mapped;
            } else {
                ++stats_.reanchors;
                ++stretch;
            }
        }

        // the base the reference continues into
        bool have_next = backwards ? position > 0 : position + k_ < region.size();
        if (!have_next)
            break;
        const char wanted = backwards ? region[position - 1] : region[position + k_];

        auto node_neighbors = neighbors(node, backwards);
        int chosen = -1;
        for (size_t i = 0; i < node_neighbors.size(); ++i)
            if (added_base(node_neighbors[i], backwards) == wanted) {
                chosen = int(i);
                break;
            }

        if (node_neighbors.size() > 1) {
            ++stats_.branches;
            if (chosen < 0)
                ++stats_.branches_skipped;
            else {
                const Probe probe{position, region.size(), &reference};
                auto rows = describe(node_neighbors, backwards, previous, &probe);
                for (size_t i = 0; i < rows.size(); ++i) {
                    BranchFeature &f = rows[i];
                    f.dataset = dataset;
                    f.label = entry.id;
                    f.spacer_key = entry.spacer_key;
                    f.walked = walked;
                    f.target = int(i) == chosen ? 1 : 0;

                    if (f.target)
                        ++stats_.positives;
                    else
                        ++stats_.negatives;
                    out.push_back(std::move(f));
                }
            }
        }

        if (chosen < 0) {
            // The reference leaves the graph here, which a mismatch against
            // this sample does. Drop the path and keep scanning outward; the
            // loop above acquires a node again at the next k-mer the graph
            // holds, and that node starts a new stretch.
            node = missing;
            if (!advance(position))
                break;
            continue;
        }

        const Neighbor taken = node_neighbors[size_t(chosen)];
        if (steps) {
            // The node the step leaves from, before the walk moves on to the
            // neighbour it takes.
            WalkStep s;
            s.dataset = dataset;
            s.label = entry.id;
            s.spacer_key = entry.spacer_key;
            s.backwards = backwards;
            s.stretch = stretch;
            s.step = walked;
            s.walked = walked;
            s.node = node;
            s.edge = taken.edge;
            s.previous_multiplicity = previous;
            s.multiplicity = taken.count;
            s.previous_over_current = previous > 0. && taken.count > 0. ? previous / taken.count : 0.;
            s.in_degree = neighbors(node, !backwards).size();
            s.out_degree = node_neighbors.size();
            s.at_branch = node_neighbors.size() > 1 ? 1 : 0;
            steps->push_back(std::move(s));
        }

        previous = taken.count;
        node = taken.node;
        if (!advance(position))
            break;
        ++walked;
        ++stats_.steps;
    }

    if (acquired == 0)
        ++stats_.sides_empty;
}

std::vector<BranchFeature> TopologyFeatures::collect(const std::string &dataset,
                                                     const LabelEntry &entry,
                                                     std::vector<WalkStep> *steps) {
    std::vector<BranchFeature> out;
    ++stats_.entries;
    const std::string region = entry.region();
    if (region.size() <= k_ || !dna(region)) {
        ++stats_.unmapped;
        return out;
    }

    // Every position of the region whose k-base string the graph holds, by the
    // node that spells it. The tables ahead of the branches are read against it.
    Reference reference;
    for (size_t p = 0; p + k_ <= region.size(); ++p) {
        const uint64_t node = find_node(region.substr(p, k_));
        if (node != missing)
            reference[node].push_back(p);
    }

    const size_t before = stats_.sides_mapped;
    const size_t steps_before = steps ? steps->size() : 0;

    // Right of the spacer: forward from the node ending at the spacer's end.
    if (entry.spacer_end() >= k_)
        walk(dataset, entry, region, reference, entry.spacer_end() - k_, false, out, steps);
    // Left of the spacer: backward from the node beginning at the spacer's start.
    if (entry.spacer_begin() + k_ <= region.size())
        walk(dataset, entry, region, reference, entry.spacer_begin(), true, out, steps);

    const size_t sides = stats_.sides_mapped - before;
    if (sides == 0 || (options_.require_both_sides && sides < 2)) {
        ++stats_.unmapped;
        if (options_.require_both_sides && sides < 2) {
            // One side only, and both were asked for. The branch rows go, and
            // the steps of the side that did map go with them.
            out.clear();
            if (steps)
                steps->resize(steps_before);
        }
        return out;
    }
    ++stats_.mapped;
    return out;
}

// ── Class 3 ──────────────────────────────────────────────────────────────────

// Seven identity columns and target, then what the graph shows at the branch
// and ahead of it, which is what a model reads, then the label read against the
// reference, which a model must never read.
std::vector<std::string> FeatureWriter::columns() {
    return {"dataset", "label", "spacer_key", "side", "walked", "node", "edge", "target",
            // the features
            "multiplicity", "multiplicity_proportion", "previous_over_current",
            "in_degree", "out_degree", "branch_min", "branch_max", "branch_max_over_min",
            "ahead_reach", "ahead_nodes_max", "ahead_count_min", "ahead_count_max",
            "ahead_count_max_over_min", "ahead_merge_depth", "ahead_limit",
            // the label, read against the reference
            "covered_window", "covered_from", "covered_positions", "covered", "covered_flag"};
}

FeatureWriter::FeatureWriter(const std::filesystem::path &file) : file_(file) {
    if (file_.has_parent_path() && !file_.parent_path().empty())
        std::filesystem::create_directories(file_.parent_path());
    out_.open(file_, std::ios::binary);
    if (!out_)
        throw std::runtime_error("cannot write " + file_.string());
    auto names = columns();
    for (size_t i = 0; i < names.size(); ++i)
        out_ << names[i] << (i + 1 == names.size() ? '\n' : '\t');
}

FeatureWriter::~FeatureWriter() {
    if (out_.is_open())
        out_.close();
}

void FeatureWriter::write(const BranchFeature &r) {
    out_ << r.dataset << '\t' << r.label << '\t' << r.spacer_key << '\t'
         << (r.backwards ? "left" : "right") << '\t' << r.walked << '\t' << r.node << '\t'
         << r.edge << '\t' << r.target << '\t' << tsv(r.multiplicity) << '\t'
         << tsv(r.multiplicity_proportion) << '\t' << tsv(r.previous_over_current) << '\t'
         << r.in_degree << '\t' << r.out_degree << '\t' << tsv(r.branch_min) << '\t'
         << tsv(r.branch_max) << '\t' << tsv(r.branch_max_over_min) << '\t'
         << r.ahead_reach << '\t' << r.ahead_nodes_max << '\t' << tsv(r.ahead_count_min) << '\t'
         << tsv(r.ahead_count_max) << '\t' << tsv(r.ahead_count_max_over_min) << '\t'
         << r.ahead_merge_depth << '\t' << r.ahead_limit << '\t' << r.covered_window << '\t'
         << r.covered_from << '\t' << r.covered_positions << '\t' << tsv(r.covered) << '\t'
         << r.covered_flag << '\n';
    ++rows_;
}

void FeatureWriter::write(const std::vector<BranchFeature> &rows) {
    for (const auto &r : rows)
        write(r);
}

void FeatureWriter::finish(const TopologyFeatures::Stats &stats, const std::string &graph,
                           const std::string &labels, const std::vector<std::string> &datasets) {
    out_.flush();
    out_.close();
    std::filesystem::path side = file_;
    side += ".summary.json";
    std::ofstream out(side, std::ios::binary);
    if (!out)
        return;
    out << "{\n \"table\": \"" << file_.filename().string() << "\",\n";
    out << " \"rows\": " << rows_ << ",\n";
    out << " \"graph\": \"" << graph << "\",\n";
    out << " \"labels\": \"" << labels << "\",\n";
    out << " \"datasets\": [";
    for (size_t i = 0; i < datasets.size(); ++i)
        out << (i ? ", " : "") << '"' << datasets[i] << '"';
    out << "],\n";
    out << " \"entries\": " << stats.entries << ",\n";
    out << " \"entries_mapped\": " << stats.mapped << ",\n";
    out << " \"entries_unmapped\": " << stats.unmapped << ",\n";
    out << " \"sides_mapped\": " << stats.sides_mapped << ",\n";
    out << " \"sides_empty\": " << stats.sides_empty << ",\n";
    out << " \"anchors\": " << stats.anchors << ",\n";
    out << " \"reanchors\": " << stats.reanchors << ",\n";
    out << " \"steps\": " << stats.steps << ",\n";
    out << " \"branches\": " << stats.branches << ",\n";
    out << " \"branches_skipped\": " << stats.branches_skipped << ",\n";
    out << " \"positives\": " << stats.positives << ",\n";
    out << " \"negatives\": " << stats.negatives << "\n}\n";
}

// ── Class 4 ──────────────────────────────────────────────────────────────────

// Nine identity and position columns, then what the graph shows at the node the
// step leaves from. The rows of one side of one label are in the order the walk
// took them.
std::vector<std::string> WalkWriter::columns() {
    return {"dataset", "label", "spacer_key", "side", "stretch", "step", "walked",
            "node", "edge", "previous_multiplicity", "multiplicity", "previous_over_current",
            "in_degree", "out_degree", "at_branch"};
}

WalkWriter::WalkWriter(const std::filesystem::path &file) : file_(file) {
    if (file_.has_parent_path() && !file_.parent_path().empty())
        std::filesystem::create_directories(file_.parent_path());
    out_.open(file_, std::ios::binary);
    if (!out_)
        throw std::runtime_error("cannot write " + file_.string());
    auto names = columns();
    for (size_t i = 0; i < names.size(); ++i)
        out_ << names[i] << (i + 1 == names.size() ? '\n' : '\t');
}

WalkWriter::~WalkWriter() {
    if (out_.is_open())
        out_.close();
}

void WalkWriter::write(const WalkStep &s) {
    out_ << s.dataset << '\t' << s.label << '\t' << s.spacer_key << '\t'
         << (s.backwards ? "left" : "right") << '\t' << s.stretch << '\t' << s.step << '\t'
         << s.walked << '\t' << s.node << '\t' << s.edge << '\t'
         << tsv(s.previous_multiplicity) << '\t' << tsv(s.multiplicity) << '\t'
         << tsv(s.previous_over_current) << '\t' << s.in_degree << '\t' << s.out_degree
         << '\t' << s.at_branch << '\n';
    ++rows_;
}

void WalkWriter::write(const std::vector<WalkStep> &steps) {
    for (const auto &s : steps)
        write(s);
}

} // namespace mcaat::proto
