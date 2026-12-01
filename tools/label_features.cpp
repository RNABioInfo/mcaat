// Collects the training table for a learned branch branch.
//
// For one sample, every reference-confirmed protospacer region in the label
// file is mapped into that sample's graph and walked outward from the spacer.
// At each node with more than one neighbour, one row is written per neighbour:
// the neighbour the reference continues into carries target=1, its siblings
// target=0. The columns a model reads come from topology and edge multiplicity
// alone, so nothing in them depends on a reference being present.
//
// At every branch, everything reachable ahead of it is laid out as a table of
// --depth columns, column d holding the nodes d steps on, with each node marked
// by the neighbours it can be reached from. The model's ahead_ columns are read
// from that table. Read against the reference, the same table gives each
// neighbour its label: q, the first position ahead at which its part of the
// table reaches the reference; of the --label-window positions ahead, the
// proportion from q to the end, covered; and 1 in covered_flag when that
// proportion is above --covered-threshold.
//
//   label_features --graph PREFIX --labels labels_by_dataset.json
//                  --dataset SRR14017550 --output features.tsv
//                  [--walk walk.tsv] [--threads 28] [--both-sides]
//                  [--depth 25] [--column-limit 10000] [--hit-window 3]
//                  [--label-window 300] [--covered-threshold 0.6] [--list]
//
// Writes the table and features.tsv.summary.json beside it.
//
// One region is collected without reference to any other and the graph is only
// read, so --threads N collects N of them at a time. The rows are written in
// the order the regions appear in the label file whatever the thread count is,
// and the counters of the summary are sums, so the tables and the summary of a
// run on N threads are those of a run on one.
//
// With --walk, a second table is written: one row per node the walk leaves, in
// the order it left them, each row stating the count on the edge the walk
// arrived on, the count on the edge it leaves on, the first over the second,
// and the number of neighbours with and against the direction of travel. The
// branch table is the same whether or not --walk is given.
#include "protospacer_detection/label_features.h"
#include "sdbg/sdbg.h"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

using namespace mcaat::proto;

namespace {

void usage() {
    std::cerr << "label_features --graph PREFIX --labels FILE --dataset NAME --output FILE\n"
              << "               [--walk FILE] [--threads N] [--both-sides] [--list]\n"
              << "               [--depth N] [--column-limit N] [--hit-window N]\n"
              << "               [--label-window N] [--covered-threshold X]\n"
              << "\n--threads N collects N regions at a time; 0 takes every core.\n"
              << "--depth N columns in the table ahead of a branch, 25 by default.\n"
              << "--column-limit N nodes one column may hold, 10000 by default; a column that\n"
              << "                 reaches more keeps the N with the highest count into them.\n"
              << "--hit-window N columns a reference node may sit from its position, 3.\n"
              << "--label-window N positions ahead the label is counted over, 300.\n"
              << "--covered-threshold X covered above X gives covered_flag 1, 0.6.\n";
}

} // namespace

int main(int argc, char **argv) {
    std::string graph_prefix, labels, dataset, output, walk_output;
    TopologyFeatures::Options options;
    size_t threads = 1;
    bool list = false;

    for (int i = 1; i < argc; ++i) {
        std::string flag = argv[i];
        auto value = [&]() -> std::string {
            if (i + 1 >= argc)
                throw std::invalid_argument("missing value for " + flag);
            return argv[++i];
        };
        if (flag == "--graph")
            graph_prefix = value();
        else if (flag == "--labels")
            labels = value();
        else if (flag == "--dataset")
            dataset = value();
        else if (flag == "--output")
            output = value();
        else if (flag == "--walk")
            walk_output = value();
        else if (flag == "--threads")
            threads = std::stoul(value());
        else if (flag == "--both-sides")
            options.require_both_sides = true;
        else if (flag == "--depth")
            options.depth = std::stoul(value());
        else if (flag == "--column-limit")
            options.column_limit = std::stoul(value());
        else if (flag == "--hit-window")
            options.hit_window = std::stoul(value());
        else if (flag == "--label-window")
            options.label_window = std::stoul(value());
        else if (flag == "--covered-threshold")
            options.covered_threshold = std::stod(value());
        else if (flag == "--list")
            list = true;
        else if (flag == "-h" || flag == "--help") {
            usage();
            return 0;
        } else {
            std::cerr << "unknown flag " << flag << "\n";
            usage();
            return 2;
        }
    }

    if (labels.empty()) {
        usage();
        return 2;
    }
    if (threads == 0)
        threads = std::max(1u, std::thread::hardware_concurrency());
    if (options.depth == 0 || options.column_limit == 0) {
        std::cerr << "--depth and --column-limit must be at least 1\n";
        return 2;
    }

    try {
        LabelReader reader(labels);

        if (list) {
            std::cout << "datasets in " << labels << ": " << reader.datasets().size()
                      << ", entries: " << reader.size() << "\n";
            for (const auto &name : reader.datasets())
                std::cout << name << '\t' << reader.entries(name).size() << '\n';
            return 0;
        }

        if (graph_prefix.empty() || output.empty()) {
            usage();
            return 2;
        }
        if (dataset.empty()) {
            auto names = reader.datasets();
            if (names.size() != 1) {
                std::cerr << "--dataset is required: the label file holds " << names.size()
                          << " datasets and a graph belongs to one of them\n";
                return 2;
            }
            dataset = names.front();
        }
        if (!reader.has(dataset)) {
            std::cerr << "no labels for " << dataset << " in " << labels << "\n";
            return 1;
        }

        const auto &entries = reader.entries(dataset);
        std::cerr << "dataset " << dataset << ": " << entries.size() << " labelled regions\n";
        // A thread with no region to collect is a thread not worth starting.
        if (!entries.empty() && threads > entries.size())
            threads = entries.size();

        SDBG graph;
        graph.LoadFromFile(graph_prefix.c_str());
        std::cerr << "graph " << graph_prefix << ": k=" << graph.k() << ", " << graph.size()
                  << " edges\n";

        FeatureWriter writer(output);
        std::unique_ptr<WalkWriter> steps_writer;
        if (!walk_output.empty())
            steps_writer = std::make_unique<WalkWriter>(walk_output);

        // One TopologyFeatures per thread, all over the one graph. The regions
        // of a block are taken by whichever thread is free, each writing its
        // rows into the slot of the region it took, and the slots are written
        // out in order once the block is through. The thread count therefore
        // changes how long the pass takes and nothing else.
        std::vector<TopologyFeatures> workers;
        workers.reserve(threads);
        for (size_t t = 0; t < threads; ++t)
            workers.emplace_back(graph, options);
        const size_t block = threads * 4;
        std::vector<std::vector<BranchFeature>> rows(block);
        std::vector<std::vector<WalkStep>> steps(block);

        const auto began = std::chrono::steady_clock::now();
        for (size_t first = 0; first < entries.size(); first += block) {
            const size_t last = std::min(first + block, entries.size());
            std::atomic<size_t> next{first};
            auto take = [&](size_t worker) {
                for (size_t i = next++; i < last; i = next++) {
                    std::vector<WalkStep> *mine = steps_writer ? &steps[i - first] : nullptr;
                    if (mine)
                        mine->clear();
                    rows[i - first] = workers[worker].collect(dataset, entries[i], mine);
                }
            };
            std::vector<std::thread> pool;
            for (size_t t = 1; t < threads; ++t)
                pool.emplace_back(take, t);
            take(0);
            for (auto &thread : pool)
                thread.join();
            for (size_t i = first; i < last; ++i) {
                writer.write(rows[i - first]);
                if (steps_writer)
                    steps_writer->write(steps[i - first]);
            }
        }
        const auto seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - began).count();

        TopologyFeatures::Stats s;
        for (const auto &worker : workers)
            s.add(worker.stats());
        writer.finish(s, graph_prefix, labels, {dataset});

        std::cerr << "regions mapped " << s.mapped << " of " << s.entries << ", sides mapped "
                  << s.sides_mapped << ", empty " << s.sides_empty << "\n"
                  << "steps " << s.steps << ", re-anchors " << s.reanchors << "\n"
                  << "branches " << s.branches << ", of them without the reference base "
                  << s.branches_skipped << "\n"
                  << "rows " << writer.rows() << " (positives " << s.positives << ", negatives "
                  << s.negatives << ")\n"
                  << "wrote " << output << " in " << seconds << " s on " << threads
                  << (threads == 1 ? " thread\n" : " threads\n");
        if (steps_writer)
            std::cerr << "steps on the path " << steps_writer->rows() << ", wrote " << walk_output
                      << "\n";
        return 0;
    } catch (const std::exception &error) {
        std::cerr << "label_features: " << error.what() << "\n";
        return 1;
    }
}
