#!/usr/bin/env python3
"""Fit the branch model on the feature tables and report what it does on runs it never saw.

At a branch the model gives every neighbour a number from 0 to 1, its estimate
of covered: the proportion of the positions ahead that the neighbour's path can
share with the reference. MCAAT takes the neighbour with the highest estimate.

The inputs are columns read from the graph alone. By default, --inputs node,
they are the eight read at the branch node and at the neighbour one step on:
the count, its proportion, previous over current, the neighbour's in- and
out-degree, and the branch's lowest, highest and highest over lowest count.
--inputs all adds the seven ahead_ columns read from the table ahead of the
branch, which a model then needs built wherever it is used. The identity
columns, the old 0/1 target and the covered_ columns, which are read against
the reference, are never inputs; covered is the value fitted, with LightGBM's
cross-entropy objective, which takes a target anywhere from 0 to 1.

Whole runs are held out, so no branch of a test run is seen in fitting, and a
further set of runs is held out of fitting to decide when to stop adding trees.
On the test runs the report counts, per 100 branches, how often the neighbour
with the highest estimate has covered_flag 1, against taking the largest count
and against a random pick, over all branches and over the close ones, where the
largest count is under 60 in 100 of the counts at the branch. It then compares
the estimates with the actual covered, in ten bins.

Only branches with at least --min-window positions ahead are used, 300 by
default, since covered is counted over those positions.

Beside the model it saves model_check.tsv: 1000 test rows, their inputs as the
model received them and LightGBM's estimate for each, so that an evaluation of
the model outside LightGBM can be checked against LightGBM's own.

    python3 scripts/train_branch_model.py /vol/d/data/ml/features_all.tsv \\
        --inputs node --out /vol/d/data/ml/model_node

With one run only, --hold-out label holds out labelled regions instead of runs.
That shows the script runs end to end, not that the model carries to a sample
it has never seen.
"""
import argparse
import os
from pathlib import Path
import sys
import time
import warnings

import lightgbm
import numpy as np
import pandas as pd

# Read at the branch node, and at the neighbour one step on.
NODE = ["multiplicity", "multiplicity_proportion", "previous_over_current",
        "in_degree", "out_degree", "branch_min", "branch_max", "branch_max_over_min"]
# Read from the table ahead of the branch.
AHEAD = ["ahead_reach", "ahead_nodes_max", "ahead_count_min", "ahead_count_max",
         "ahead_count_max_over_min", "ahead_merge_depth", "ahead_limit"]
INPUTS = {"node": NODE, "all": NODE + AHEAD}
BRANCH = ["dataset", "label", "side", "walked"]
LABEL = ["target", "covered_window", "covered", "covered_flag"]


def read(paths, inputs):
    types = {"dataset": "category", "label": "category", "side": "category",
             "walked": np.int32, "target": np.int8, "covered_window": np.int32,
             "covered": np.float32, "covered_flag": np.int8}
    types.update({f: np.float32 for f in inputs})
    frames = [pd.read_csv(p, sep="\t", usecols=BRANCH + LABEL + inputs, dtype=types)
              for p in paths]
    frame = pd.concat(frames, ignore_index=True) if len(frames) > 1 else frames[0]
    # Kept as categories: as Python strings, three columns over tens of
    # millions of rows would take gigabytes.
    for column in ("dataset", "label", "side"):
        frame[column] = frame[column].astype("category")
    return frame


def split(frame, unit, test_fraction, valid_fraction, seed):
    """Assign every row to train, valid or test by its run, or by its labelled region."""
    units = sorted(str(u) for u in frame[unit].unique())
    if len(units) < 3:
        raise SystemExit("holding out by %s needs at least three of them, there are %d; "
                         "--hold-out label tests the script on a single run" % (unit, len(units)))
    order = np.random.default_rng(seed).permutation(units)
    n_test = max(1, round(len(units) * test_fraction))
    n_valid = max(1, round((len(units) - n_test) * valid_fraction))
    part = {u: "test" for u in order[:n_test]}
    part.update({u: "valid" for u in order[n_test:n_test + n_valid]})
    part.update({u: "train" for u in order[n_test + n_valid:]})
    # Through the category codes, one byte a row, rather than a string a row.
    parts = ["test", "train", "valid"]
    lookup = np.array([parts.index(part.get(str(c), "train"))
                       for c in frame[unit].cat.categories], dtype=np.int8)
    return pd.Categorical.from_codes(lookup[frame[unit].cat.codes.to_numpy()], categories=parts)


def picks(frame, score):
    """Per branch, the mean covered_flag, target and covered over its highest-scoring neighbours.

    Neighbours tied on the highest score share the pick, so each is credited 1
    over their number, which is what a random choice among them would score.
    """
    best = frame.groupby("branch")[score].transform("max")
    top = frame[frame[score] == best]
    return top.groupby("branch")[["covered_flag", "target", "covered"]].mean()


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("tables", nargs="+", type=Path,
                        help="feature tables: features_all.tsv, or one per run")
    parser.add_argument("--out", type=Path, required=True, help="folder for the model and report")
    parser.add_argument("--hold-out", choices=("dataset", "label"), default="dataset",
                        help="what is held out whole: runs, or labelled regions")
    parser.add_argument("--test-fraction", type=float, default=0.2)
    parser.add_argument("--valid-fraction", type=float, default=0.1,
                        help="of what is left after the test set, held out to stop adding trees")
    parser.add_argument("--inputs", choices=sorted(INPUTS), default="node",
                        help="node: the eight columns read at the branch node; "
                             "all: those and the seven read from the table ahead")
    parser.add_argument("--min-window", type=int, default=300,
                        help="branches with fewer positions ahead are not used")
    parser.add_argument("--trees", type=int, default=2000, help="the most trees to add")
    parser.add_argument("--threads", type=int, default=os.cpu_count())
    parser.add_argument("--seed", type=int, default=1)
    options = parser.parse_args()
    options.out.mkdir(parents=True, exist_ok=True)
    began = time.time()
    lines = []

    def say(text=""):
        print(text, flush=True)
        lines.append(text)

    inputs = INPUTS[options.inputs]
    frame = read(options.tables, inputs)
    rows = len(frame)
    frame = frame[frame["covered_window"] >= options.min_window].reset_index(drop=True)
    # observed=True: only the combinations present, not every run with every
    # label with every side.
    frame["branch"] = frame.groupby(BRANCH, sort=False, observed=True).ngroup()
    say("inputs, --inputs %s: %s" % (options.inputs, " ".join(inputs)))
    say("rows read %d; with at least %d positions ahead %d, at %d branches, from %d runs"
        % (rows, options.min_window, len(frame), frame["branch"].nunique(),
           frame["dataset"].nunique()))

    frame["part"] = split(frame, options.hold_out, options.test_fraction,
                          options.valid_fraction, options.seed)
    sets = {name: frame[frame["part"] == name] for name in ("train", "valid", "test")}
    for name, part in sets.items():
        say("%-5s %4d %s, %8d branches, %9d rows" % (
            name, part[options.hold_out].nunique(),
            "runs" if options.hold_out == "dataset" else "labelled regions",
            part["branch"].nunique(), len(part)))
    (frame.drop_duplicates(options.hold_out)[[options.hold_out, "part"]]
     .sort_values([ "part", options.hold_out])
     .to_csv(options.out / "split.tsv", sep="\t", index=False))

    # eval_set is what every LightGBM version takes; 4.7 accepts it and warns
    # that eval_X and eval_y replace it, which versions before 4.7 do not know.
    warnings.filterwarnings("ignore", message=".*eval_set.*deprecated.*")
    model = lightgbm.LGBMRegressor(
        objective="cross_entropy", n_estimators=options.trees, learning_rate=0.05,
        num_leaves=63, min_child_samples=100, subsample=0.8, subsample_freq=1,
        colsample_bytree=0.9, n_jobs=options.threads, random_state=options.seed, verbose=-1)
    model.fit(sets["train"][inputs], sets["train"]["covered"],
              eval_set=[(sets["valid"][inputs], sets["valid"]["covered"])],
              callbacks=[lightgbm.early_stopping(50, verbose=False)])
    say("trees kept %d of at most %d, chosen on the held-out validation set"
        % (model.best_iteration_ or options.trees, options.trees))
    model.booster_.save_model(str(options.out / "model.txt"),
                              num_iteration=model.best_iteration_)

    test = sets["test"].copy()
    test["estimate"] = model.predict(test[inputs], num_iteration=model.best_iteration_)
    # LightGBM's own estimates for 1000 test rows, with the inputs as the model
    # received them, for checking an evaluation of the model made elsewhere.
    sample = test.sample(n=min(1000, len(test)), random_state=options.seed)
    with open(options.out / "model_check.tsv", "w") as out:
        out.write("\t".join(inputs + ["estimate"]) + "\n")
        for values, estimate in zip(sample[inputs].to_numpy(dtype=np.float32),
                                    sample["estimate"].to_numpy()):
            out.write("\t".join("%.9g" % v for v in values) + "\t%.17g\n" % estimate)
    test["random"] = 0.  # every neighbour ties, so each scores its share of the branch
    close = test.groupby("branch")["multiplicity_proportion"].max() < 0.6
    results = {"the model": picks(test, "estimate"),
               "the largest count": picks(test, "multiplicity"),
               "a random neighbour": picks(test, "random")}

    say()
    say("on the test set, %d branches, %d of them close"
        % (len(close), int(close.sum())))
    for column, what in (("covered_flag", "picks a neighbour with covered_flag 1"),
                         ("target", "picks the neighbour the reference takes")):
        say(what + ", per 100 branches:")
        say("  %-22s %14s %16s" % ("", "all branches", "close branches"))
        for name, per in results.items():
            say("  %-22s %14.1f %16.1f" % (name, 100 * per[column].mean(),
                                           100 * per[column][close].mean() if close.any() else 0.))
    say()
    say("the estimate against the actual covered, test rows in ten bins:")
    say("  %-12s %9s %15s %15s" % ("estimate", "rows", "mean estimate", "mean covered"))
    bins = pd.cut(test["estimate"], np.linspace(0, 1, 11), include_lowest=True)
    for interval, part in test.groupby(bins, observed=True):
        say("  %-12s %9d %15.3f %15.3f" % ("%.1f to %.1f" % (interval.left if interval.left > 0
                                                              else 0., interval.right),
                                           len(part), part["estimate"].mean(),
                                           part["covered"].mean()))
    say()
    gain = model.booster_.feature_importance(importance_type="gain")
    say("what the trees split on, as a proportion of the total gain:")
    for name, share in sorted(zip(inputs, gain / gain.sum()), key=lambda p: -p[1]):
        say("  %-26s %5.1f in 100" % (name, 100 * share))
    say()
    say("written: %s, %s, %s, %s; %.0f s" % (options.out / "model.txt", options.out / "model_check.tsv",
                                             options.out / "split.tsv", options.out / "report.txt",
                                             time.time() - began))
    (options.out / "report.txt").write_text("\n".join(lines) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
