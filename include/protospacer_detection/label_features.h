// Training data for a learned branch branch, built from reference-confirmed
// protospacer regions.
//
// A label is one place in a reference catalogue where a spacer detected in a
// sample matches at full length with no mismatch, together with 1250 bases of
// reference sequence on each side. The reference region therefore spells the
// path the extension should have taken through that sample's graph.
//
// Walking that path outward from the spacer, every node with more than one
// neighbour is a branch the beam search has to make. The neighbour the
// reference continues into is a positive; its siblings are negatives. The
// reference decides which is which and is then discarded: every feature
// recorded for a neighbour comes from graph topology and edge multiplicity
// alone, so a model fitted on them consults no reference when it runs.
//
//   LabelReader       reads labels_by_dataset.json and hands out one dataset's
//                     entries.
//   TopologyFeatures  maps an entry's region into the graph and collects the
//                     features of every neighbour at every branch on it.
//   FeatureWriter     writes those rows as a table, with a summary beside it.
#ifndef MCAAT_PROTOSPACER_LABEL_FEATURES_H
#define MCAAT_PROTOSPACER_LABEL_FEATURES_H

#include "sdbg/sdbg.h"
#include <cstdint>
#include <filesystem>
#include <fstream>
#include <map>
#include <string>
#include <unordered_map>
#include <vector>

namespace mcaat::proto {

// One reference-confirmed protospacer region.
struct LabelEntry {
    std::string id;          // label identifier, e.g. L00001
    std::string spacer_key;  // spacer identifier, e.g. S000116
    std::string left;        // reference sequence before the spacer
    std::string spacer;      // the spacer, as detected in the sample
    std::string right;       // reference sequence after the spacer
    std::string record;      // reference record the region was taken from
    std::string strand;      // plus or minus, relative to that record
    std::vector<std::string> arrays; // array:index positions in this sample
    size_t region_begin = 0, region_end = 0; // coordinates in the record

    std::string region() const { return left + spacer + right; }
    size_t spacer_begin() const { return left.size(); }
    size_t spacer_end() const { return left.size() + spacer.size(); }
};

// Class 1. Reads the label file and serves the entries of one dataset.
class LabelReader {
  public:
    explicit LabelReader(const std::filesystem::path &file);

    bool has(const std::string &dataset) const;
    const std::vector<LabelEntry> &entries(const std::string &dataset) const;
    std::vector<std::string> datasets() const;
    size_t size() const;  // entries over all datasets
    const std::map<std::string, std::string> &meta() const { return meta_; }

  private:
    std::map<std::string, std::vector<LabelEntry>> by_dataset_;
    std::map<std::string, std::string> meta_;
    static const std::vector<LabelEntry> empty_;
};

// One neighbour at one branch: what the graph shows at the branch node, and
// whether the reference continues into this neighbour.
//
// Every value is read at the branch node or at the neighbour one step from it.
// The counts are recorded as they are, and choosing between the neighbours is
// the job of the model fitted on these rows.
struct BranchFeature {
    std::string dataset, label, spacer_key;
    bool backwards = false;      // true walking left of the spacer, false walking right
    size_t walked = 0;           // steps taken on this side when the branch is met
    uint64_t node = 0, edge = 0; // the neighbour, and the edge to it
    int target = 0;              // 1 when the reference continues into this neighbour

    double multiplicity = 0;            // the count on the edge to this neighbour
    double multiplicity_proportion = 0; // that count over the sum of the counts at the branch
    double previous_over_current = 0;   // the count the walk arrived on, over this count;
                                        // 0 at the first node of a stretch
    size_t in_degree = 0;           // this neighbour's neighbours against the direction of travel
    size_t out_degree = 0;          // its neighbours in the direction of travel
    double branch_min = 0;          // the lowest count among the neighbours at the branch
    double branch_max = 0;          // the highest count among them
    double branch_max_over_min = 0; // branch_max over branch_min

    // From the table of everything reachable ahead of the branch, column d
    // holding the nodes d steps on. Graph only, for the model.
    size_t ahead_reach = 0;          // the deepest column holding a node from this neighbour
    size_t ahead_nodes_max = 0;      // the most nodes from this neighbour in one column
    double ahead_count_min = 0;      // the lowest count into its nodes in one column
    double ahead_count_max = 0;      // the highest
    double ahead_count_max_over_min = 0; // ahead_count_max over ahead_count_min
    size_t ahead_merge_depth = 0;    // the first column where one of its nodes is also reached
                                     // from another neighbour; 0 if none
    int ahead_limit = 0;             // 1 when a column of this branch's table was full

    // From the same table against the reference. For the target, never for the model.
    //
    // The table reaches the reference again where this neighbour's part of a
    // column holds the node that spells the position that many steps ahead,
    // within the hit window. From that node on, this neighbour's path can be
    // the reference's own, so every position from there to the end of the
    // window counts as covered.
    size_t covered_window = 0;    // N: positions ahead the reference spells, up to the label window
    size_t covered_from = 0;      // q: the first position this neighbour's part of the table
                                  // reaches the reference at; 0 when it never does
    size_t covered_positions = 0; // L: N - q + 1 when q lies within the window, otherwise 0
    double covered = 0;           // L over N
    int covered_flag = 0;         // 1 when covered is above the threshold
};

// One step of the reference path, with what the graph states at the node the
// step leaves from.
//
// The table above is the neighbours at a branch, one row each. This is the path
// itself, one row per node the walk leaves, in the order it left them.
//
// The previous count is the count on the edge the walk arrived on. Where the
// reference leaves the graph the walk keeps scanning outward and picks the path
// up again further along, and the node it picks up at was found by lookup, not
// reached along an edge, so the first node of every stretch has no previous
// count and carries 0. The stretch number counts those breaks: 0 before the
// first one.
struct WalkStep {
    std::string dataset, label, spacer_key;
    bool backwards = false;    // true walking left of the spacer, false walking right
    size_t stretch = 0;        // which run of nodes this step belongs to
    size_t step = 0;           // steps taken on this side before this one
    size_t walked = 0;         // the same count as step
    uint64_t node = 0;         // the node the step leaves from
    uint64_t edge = 0;         // the edge it leaves on
    double previous_multiplicity = 0; // the count on the edge the walk arrived on
    double multiplicity = 0;          // the count on the edge it leaves on
    double previous_over_current = 0; // previous_multiplicity over multiplicity;
                                      // 0 at the first node of a stretch
    size_t in_degree = 0;      // the node's neighbours against the direction of travel
    size_t out_degree = 0;     // its neighbours in the direction of travel
    int at_branch = 0;         // 1 when out_degree is above 1
};

// Class 2. Finds the nodes of a region and collects the features.
//
// One entry is collected without reference to any other, and the graph is only
// read. The only state collect changes is this object's own counters, so a set
// of entries is collected on several threads by giving each thread a
// TopologyFeatures of its own over the one graph and adding the counters
// together at the end. Nothing in the rows depends on which thread collected
// them or on the order they were collected in.
class TopologyFeatures {
  public:
    struct Options {
        bool require_both_sides = false; // drop a region that maps on one side only
        // Columns in the table ahead of a branch. The nodes reachable in d steps
        // grow about sevenfold every 10 steps, and at 30 four in five branches
        // fill a column; a bubble made by one differing base rejoins at 24.
        size_t depth = 25;
        // Nodes one column may hold. When more are reached, the ones with the
        // highest count into them are kept and the rest are not followed. On
        // ten labelled regions of SRR14017565, 2000 filled a column at 21 in
        // 100 branches, 5000 at 2 of 2718 branches and 10000 at none.
        size_t column_limit = 10000;
        size_t hit_window = 3;           // columns a reference node may sit from its position
        size_t label_window = 300;       // positions ahead the label is counted over
        double covered_threshold = 0.6;  // covered above this gives covered_flag 1
    };
    struct Stats {
        size_t entries = 0, mapped = 0, unmapped = 0;
        size_t anchors = 0, reanchors = 0, steps = 0;
        size_t branches = 0, positives = 0, negatives = 0;
        size_t branches_skipped = 0; // the reference base had no neighbour
        size_t sides_mapped = 0, sides_empty = 0;
        // Adds another set of counters into this one. Entries collected on
        // several threads are counted by one TopologyFeatures each, and the
        // totals of the pass are the sums of those counters.
        void add(const Stats &other);
    };

    // A neighbour of a node: the node, the edge to it and the count on that edge.
    struct Neighbor {
        uint64_t node = 0, edge = 0;
        double count = 0;
    };

    explicit TopologyFeatures(const SDBG &graph);
    TopologyFeatures(const SDBG &graph, Options options);

    // Every neighbour at every branch on this entry's reference path. Given a
    // vector for the steps, every step of that path is appended to it as well,
    // and passing none collects the branch rows alone at no extra cost.
    std::vector<BranchFeature> collect(const std::string &dataset, const LabelEntry &entry,
                                       std::vector<WalkStep> *steps = nullptr);

    // The columns a model reads, for every neighbour at one branch, computed as
    // collect computes them, with no reference: the identity and label columns
    // stay empty. The neighbours are the branch node's, in the direction of
    // travel, as the graph gives them, and previous is the count on the edge the
    // walk arrived on, 0 when it arrived on none. With table false the table
    // ahead is not built and the ahead_ columns stay 0, for a model that reads
    // only what the branch node shows. The graph is only read, so any number
    // of threads may call this at once.
    std::vector<BranchFeature> branch(const std::vector<Neighbor> &node_neighbors, bool backwards,
                                      double previous, bool table = true) const;

    const Stats &stats() const { return stats_; }
    const Options &options() const { return options_; }
    size_t k() const { return k_; }

  private:
    const SDBG &graph_;
    Options options_;
    size_t k_ = 0;
    Stats stats_{};

    // Graph access, kept identical to ProtospacerWorkflow so that a feature
    // measured here is the feature the extension sees.
    std::string label(uint64_t node) const;
    uint64_t find_node(const std::string &word) const;
    std::vector<Neighbor> neighbors(uint64_t node, bool backwards) const;
    char added_base(const Neighbor &arc, bool backwards) const;

    // The region's positions, by the node that spells each one.
    using Reference = std::unordered_map<uint64_t, std::vector<size_t>>;

    // Where a branch sits in its region, for reading the table against the
    // region's reference.
    struct Probe {
        size_t position = 0, region_size = 0;
        const Reference *reference = nullptr;
    };

    // What the table ahead of one branch gives one of its neighbours. The last
    // three are read against the reference and stay 0 without a probe.
    struct Ahead {
        size_t reach = 0, nodes_max = 0, merge_depth = 0;
        double count_min = 0, count_max = 0;
        bool limit = false;
        size_t window = 0, from = 0, positions = 0;
    };
    std::vector<Ahead> ahead(const std::vector<Neighbor> &start, bool backwards,
                             const Probe *probe) const;

    // One row per neighbour at a branch: the model's columns, and with a probe
    // the label columns as well. Without the table, the ahead_ columns stay 0.
    std::vector<BranchFeature> describe(const std::vector<Neighbor> &node_neighbors, bool backwards,
                                        double previous, const Probe *probe,
                                        bool with_table = true) const;

    void walk(const std::string &dataset, const LabelEntry &entry, const std::string &region,
              const Reference &reference, size_t start, bool backwards,
              std::vector<BranchFeature> &out, std::vector<WalkStep> *steps);
};

// A number as FeatureWriter writes it into the table: a whole number in full,
// any other to six significant digits.
std::string table_number(double value);

// Class 3. Writes the rows out.
class FeatureWriter {
  public:
    explicit FeatureWriter(const std::filesystem::path &file);
    ~FeatureWriter();

    void write(const std::vector<BranchFeature> &rows);
    void write(const BranchFeature &row);
    // A summary beside the table: <file>.summary.json
    void finish(const TopologyFeatures::Stats &stats, const std::string &graph,
                const std::string &labels, const std::vector<std::string> &datasets);
    size_t rows() const { return rows_; }
    static std::vector<std::string> columns();

  private:
    std::filesystem::path file_;
    std::ofstream out_;
    size_t rows_ = 0;
};

// Class 4. Writes the steps of the path out, one row per step.
class WalkWriter {
  public:
    explicit WalkWriter(const std::filesystem::path &file);
    ~WalkWriter();

    void write(const std::vector<WalkStep> &steps);
    void write(const WalkStep &step);
    size_t rows() const { return rows_; }
    static std::vector<std::string> columns();

  private:
    std::filesystem::path file_;
    std::ofstream out_;
    size_t rows_ = 0;
};

} // namespace mcaat::proto
#endif
