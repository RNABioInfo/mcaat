#include "protospacer_detection/branch_model.h"

#include <cmath>
#include <cstdlib>
#include <fstream>
#include <map>
#include <sstream>
#include <stdexcept>

namespace mcaat::proto {
namespace {

using Column = double (*)(const BranchFeature &);

// The columns of the feature table read from the graph alone: the only ones a
// model may read.
const std::vector<std::pair<std::string, Column>> &graph_columns() {
    static const std::vector<std::pair<std::string, Column>> columns = {
        {"multiplicity", [](const BranchFeature &f) { return f.multiplicity; }},
        {"multiplicity_proportion", [](const BranchFeature &f) { return f.multiplicity_proportion; }},
        {"previous_over_current", [](const BranchFeature &f) { return f.previous_over_current; }},
        {"in_degree", [](const BranchFeature &f) { return double(f.in_degree); }},
        {"out_degree", [](const BranchFeature &f) { return double(f.out_degree); }},
        {"branch_min", [](const BranchFeature &f) { return f.branch_min; }},
        {"branch_max", [](const BranchFeature &f) { return f.branch_max; }},
        {"branch_max_over_min", [](const BranchFeature &f) { return f.branch_max_over_min; }},
        {"ahead_reach", [](const BranchFeature &f) { return double(f.ahead_reach); }},
        {"ahead_nodes_max", [](const BranchFeature &f) { return double(f.ahead_nodes_max); }},
        {"ahead_count_min", [](const BranchFeature &f) { return f.ahead_count_min; }},
        {"ahead_count_max", [](const BranchFeature &f) { return f.ahead_count_max; }},
        {"ahead_count_max_over_min", [](const BranchFeature &f) { return f.ahead_count_max_over_min; }},
        {"ahead_merge_depth", [](const BranchFeature &f) { return double(f.ahead_merge_depth); }},
        {"ahead_limit", [](const BranchFeature &f) { return double(f.ahead_limit); }},
    };
    return columns;
}

std::vector<std::string> words(const std::string &line, char by) {
    std::vector<std::string> out;
    std::string word;
    std::istringstream in(line);
    while (std::getline(in, word, by))
        if (!word.empty())
            out.push_back(word);
    return out;
}

template <class T> std::vector<T> numbers(const std::map<std::string, std::string> &fields,
                                          const std::string &name, size_t expected) {
    const auto found = fields.find(name);
    if (found == fields.end() && expected == 0)
        return {}; // a tree of one leaf has no splits to list
    if (found == fields.end())
        throw std::runtime_error("branch model: a tree has no " + name);
    std::vector<T> out;
    for (const auto &w : words(found->second, ' ')) {
        char *end = nullptr;
        const double v = std::strtod(w.c_str(), &end);
        if (end == w.c_str() || *end != '\0')
            throw std::runtime_error("branch model: " + name + " holds " + w);
        out.push_back(T(v));
    }
    if (out.size() != expected)
        throw std::runtime_error("branch model: " + name + " has " + std::to_string(out.size()) +
                                 " values, not " + std::to_string(expected));
    return out;
}

} // namespace

BranchModel::BranchModel(const std::filesystem::path &file) {
    std::ifstream in(file, std::ios::binary);
    if (!in)
        throw std::runtime_error("cannot open branch model " + file.string());
    std::map<std::string, std::string> header, fields;
    bool in_tree = false, ended = false;
    const auto finish_tree = [&]() {
        const auto leaves = numbers<size_t>(fields, "num_leaves", 1).front();
        if (leaves < 1)
            throw std::runtime_error("branch model: a tree has no leaves");
        if (numbers<size_t>(fields, "num_cat", 1).front() != 0)
            throw std::runtime_error("branch model: categorical splits are not read");
        if (fields.count("is_linear") && fields.at("is_linear") != "0")
            throw std::runtime_error("branch model: linear trees are not read");
        Tree t;
        t.feature = numbers<int>(fields, "split_feature", leaves - 1);
        t.threshold = numbers<double>(fields, "threshold", leaves - 1);
        t.decision = numbers<int>(fields, "decision_type", leaves - 1);
        t.left = numbers<int>(fields, "left_child", leaves - 1);
        t.right = numbers<int>(fields, "right_child", leaves - 1);
        t.leaf = numbers<double>(fields, "leaf_value", leaves);
        for (size_t i = 0; i + 1 < leaves; ++i) {
            if (t.decision[i] & 1)
                throw std::runtime_error("branch model: categorical splits are not read");
            if (t.feature[i] < 0 || size_t(t.feature[i]) >= names_.size())
                throw std::runtime_error("branch model: a split reads an input the model lacks");
            for (int child : {t.left[i], t.right[i]})
                if (child >= int(leaves) - 1 || (child < 0 && ~child >= int(leaves)))
                    throw std::runtime_error("branch model: a split points outside its tree");
        }
        trees_.push_back(std::move(t));
        fields.clear();
    };

    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        if (line.rfind("Tree=", 0) == 0) {
            if (in_tree)
                finish_tree();
            if (names_.empty()) {
                // The header is complete once the first tree starts.
                if (header["version"] != "v3" && header["version"] != "v4")
                    throw std::runtime_error("branch model: not a LightGBM v3 or v4 text model");
                if (header["objective"] != "cross_entropy")
                    throw std::runtime_error("branch model: objective is " + header["objective"] +
                                             ", not cross_entropy");
                if (header["num_class"] != "1" || header["num_tree_per_iteration"] != "1")
                    throw std::runtime_error("branch model: not a single-output model");
                names_ = words(header["feature_names"], ' ');
                if (names_.empty() || std::to_string(names_.size() - 1) != header["max_feature_idx"])
                    throw std::runtime_error("branch model: feature_names and max_feature_idx disagree");
                for (const auto &name : names_) {
                    size_t at = 0;
                    while (at < graph_columns().size() && graph_columns()[at].first != name)
                        ++at;
                    if (at == graph_columns().size())
                        throw std::runtime_error("branch model: input " + name +
                                                 " is not a graph column of the feature table");
                    if (name == "previous_over_current")
                        previous_ = int(column_.size());
                    column_.push_back(at);
                }
            }
            in_tree = true;
            continue;
        }
        if (line == "end of trees") {
            if (in_tree)
                finish_tree();
            ended = true;
            break;
        }
        if (line == "average_output")
            throw std::runtime_error("branch model: a random forest averages its trees; not read");
        const auto eq = line.find('=');
        if (eq != std::string::npos)
            (in_tree ? fields : header)[line.substr(0, eq)] = line.substr(eq + 1);
    }
    if (!ended || trees_.empty())
        throw std::runtime_error("branch model: " + file.string() + " holds no complete tree list");

    // LightGBM's own estimates, saved by the training script, recomputed here.
    const auto check_file = file.parent_path() / "model_check.tsv";
    std::ifstream check(check_file, std::ios::binary);
    if (!check)
        throw std::runtime_error("no " + check_file.string() +
                                 " beside the branch model, so its evaluation cannot be checked; "
                                 "refit it with scripts/train_branch_model.py");
    if (!std::getline(check, line))
        throw std::runtime_error(check_file.string() + " is empty");
    if (!line.empty() && line.back() == '\r')
        line.pop_back();
    auto expected = names_;
    expected.push_back("estimate");
    if (words(line, '\t') != expected)
        throw std::runtime_error(check_file.string() + " does not list the model's inputs");
    double worst = 0.;
    while (std::getline(check, line)) {
        if (!line.empty() && line.back() == '\r')
            line.pop_back();
        const auto values = words(line, '\t');
        if (values.size() != expected.size())
            throw std::runtime_error(check_file.string() + ": a row has the wrong number of values");
        std::vector<float> x;
        for (size_t i = 0; i < names_.size(); ++i)
            x.push_back(std::strtof(values[i].c_str(), nullptr));
        worst = std::max(worst, std::fabs(estimate(x) - std::strtod(values.back().c_str(), nullptr)));
        ++checked_;
    }
    if (!checked_ || worst > 1e-9)
        throw std::runtime_error("branch model: " + std::to_string(checked_) +
                                 " rows checked against LightGBM, largest difference " +
                                 std::to_string(worst));
}

bool BranchModel::reads_table() const {
    for (const auto &name : names_)
        if (name.rfind("ahead_", 0) == 0)
            return true;
    return false;
}

float BranchModel::as_read(double value) {
    return std::strtof(table_number(value).c_str(), nullptr);
}

std::vector<float> BranchModel::inputs(const BranchFeature &feature) const {
    std::vector<float> x;
    x.reserve(column_.size());
    for (size_t at : column_)
        x.push_back(as_read(graph_columns()[at].second(feature)));
    return x;
}

double BranchModel::estimate(const std::vector<float> &inputs) const {
    // LightGBM's numerical decision. A value within 1e-35 of 0 is 0, and a
    // missing value, which these inputs never are, takes the side the split
    // keeps for it.
    const double zero = double(1e-35f);
    double sum = 0.;
    for (const auto &t : trees_) {
        int node = t.leaf.size() > 1 ? 0 : -1;
        while (node >= 0) {
            double v = inputs[size_t(t.feature[size_t(node)])];
            const int missing = (t.decision[size_t(node)] >> 2) & 3;
            const bool default_left = (t.decision[size_t(node)] & 2) != 0;
            if (std::isnan(v) && missing != 2)
                v = 0.;
            if (std::fabs(v) <= zero)
                v = 0.;
            if ((missing == 1 && v == 0.) || (missing == 2 && std::isnan(v)))
                node = default_left ? t.left[size_t(node)] : t.right[size_t(node)];
            else
                node = v <= t.threshold[size_t(node)] ? t.left[size_t(node)] : t.right[size_t(node)];
        }
        sum += t.leaf[size_t(~node)];
    }
    return 1. / (1. + std::exp(-sum));
}

} // namespace mcaat::proto
