// The branch model fitted by scripts/train_branch_model.py, read back for use
// inside the extension.
//
// At a branch the model gives every neighbour a number from 0 to 1, its
// estimate of covered: the proportion of the positions ahead that the
// neighbour's path can share with the reference. The file is a LightGBM tree
// ensemble saved as text. The estimate is computed as LightGBM computes it for
// the cross-entropy objective: each tree sends the inputs to one leaf, the leaf
// values are added up, and the sigmoid of the sum is the estimate.
//
// The inputs are the graph columns of BranchFeature, matched by the names the
// training table gives them. Each is rounded as FeatureWriter writes it and
// read back as a 32-bit float, as the training script reads it, so an input
// lying on a split goes the way it went in training.
//
// The training script saves model_check.tsv beside the model: rows of inputs
// with LightGBM's own estimate for each. The constructor recomputes every one
// of them and refuses the model if any differs, so a model that loads is one
// this reader evaluates as LightGBM does.
#ifndef MCAAT_PROTOSPACER_BRANCH_MODEL_H
#define MCAAT_PROTOSPACER_BRANCH_MODEL_H

#include "protospacer_detection/label_features.h"
#include <filesystem>
#include <string>
#include <vector>

namespace mcaat::proto {

class BranchModel {
  public:
    // Reads model.txt and checks it against model_check.tsv in the same
    // folder. Throws when the file is not a single-output cross-entropy model
    // with numeric splits over graph columns of BranchFeature, or when an
    // estimate in the check file is not reproduced.
    explicit BranchModel(const std::filesystem::path &file);

    // The inputs for one neighbour, in the model's order, as the training
    // script read them.
    std::vector<float> inputs(const BranchFeature &feature) const;
    // The estimate for those inputs, from 0 to 1.
    double estimate(const std::vector<float> &inputs) const;

    // A value as the training script read it from the table: written as
    // FeatureWriter writes it, then read as a 32-bit float.
    static float as_read(double value);

    // Where previous_over_current sits among the inputs, or -1 when the model
    // does not read it. It is the only input that depends on the edge a walk
    // arrived on rather than on the branch alone.
    int previous_input() const { return previous_; }

    // Whether any input is read from the table ahead of a branch (an ahead_
    // column). A model that reads none needs no table where it is used.
    bool reads_table() const;

    size_t trees() const { return trees_.size(); }
    size_t checked() const { return checked_; }
    const std::vector<std::string> &names() const { return names_; }

  private:
    struct Tree {
        std::vector<int> feature, decision, left, right;
        std::vector<double> threshold, leaf;
    };
    std::vector<Tree> trees_;
    std::vector<std::string> names_;
    std::vector<size_t> column_; // for each input, its place in the graph columns
    int previous_ = -1;
    size_t checked_ = 0;
};

} // namespace mcaat::proto
#endif
