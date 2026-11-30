#!/usr/bin/env python3
"""Check a walk table against the feature table written beside it.

label_features --walk writes one row per node the walk leaves, and the feature
table one row per neighbour at every branch. Every number in both can be
checked against the rows around it and against the other table, without the
graph and without the label file.

In the walk table, side by side and in order:

  one row per step, numbered from 0 with no gap, walked equal to step
  at_branch set exactly where out_degree is above 1
  a multiplicity above zero on every step
  previous_multiplicity 0 at the first node of a stretch, and otherwise the
      multiplicity of the row before it
  previous_over_current the quotient of those two, 0 where there is no previous

Between the tables, at every branch:

  as many feature rows as the walk's out_degree there, exactly one the target
  the target row's edge and multiplicity those of the walk step there
  multiplicity_proportion each row's multiplicity over the sum at the branch
  branch_min, branch_max and branch_max_over_min the lowest, the highest and
      their quotient, the same on every row of the branch
  previous_over_current the walk's previous_multiplicity there over the row's
      multiplicity, 0 where there is no previous
  the target row's in_degree and out_degree those of the next walk step, which
      leaves from the node the target row describes
  every branch in the feature table matched by a step at its place
  as many walk rows as the run's summary counted steps

Quotients are compared on their relative difference, because the tables are
written to six significant digits.

    python3 tests/check_walk_table.py features/SRR14017565.walk.tsv \\
        features/SRR14017565.tsv
"""
import argparse
import collections
import csv
import json
from pathlib import Path
import sys

STEP_COLUMNS = ["dataset", "label", "spacer_key", "side", "stretch", "step", "walked",
                "node", "edge", "previous_multiplicity", "multiplicity",
                "previous_over_current", "in_degree", "out_degree", "at_branch"]
BRANCH_COLUMNS = ["dataset", "label", "spacer_key", "side", "walked", "node", "edge", "target",
                  "multiplicity", "multiplicity_proportion", "previous_over_current",
                  "in_degree", "out_degree", "branch_min", "branch_max", "branch_max_over_min"]


def table(path):
    with Path(path).open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise SystemExit("no rows in " + str(path))
    return rows


def close(got, want):
    return abs(got - want) <= 1e-5 * max(1., abs(want))


def quotient(top, bottom):
    return top / bottom if top > 0 and bottom > 0 else 0.


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("walk", type=Path, help="the table written by --walk")
    parser.add_argument("features", type=Path, help="the feature table written beside it")
    parser.add_argument("--summary", type=Path,
                        help="the run's summary; the default is <features>.summary.json")
    options = parser.parse_args()

    steps = table(options.walk)
    branches = table(options.features)
    summary_path = options.summary or Path(str(options.features) + ".summary.json")

    failures = collections.Counter()

    def check(what, ok, rows=1):
        if not ok:
            failures[what] += rows

    print("walk rows %d, feature rows %d" % (len(steps), len(branches)))
    for name, rows, want in (("walk", steps, STEP_COLUMNS), ("feature", branches, BRANCH_COLUMNS)):
        if list(rows[0].keys()) != want:
            print("the %s table's columns are not the expected ones:" % name)
            print("  got    " + " ".join(rows[0].keys()))
            print("  wanted " + " ".join(want))
            return 1

    # ── the steps of one side, in the order the walk took them ───────────────
    by_side = collections.OrderedDict()
    for row in steps:
        by_side.setdefault((row["dataset"], row["label"], row["side"]), []).append(row)

    at = {}         # walk step at each place: (dataset, label, side, walked)
    following = {}  # the step after it in the same stretch, where there is one
    stretch_increments = 0
    for rows in by_side.values():
        stretch_increments += int(rows[-1]["stretch"])
        for i, row in enumerate(rows):
            check("step numbers run from 0 with no gap", int(row["step"]) == i)
            check("walked equals step", int(row["walked"]) == int(row["step"]))
            check("at_branch is set exactly where out_degree is above 1",
                  (int(row["at_branch"]) == 1) == (int(row["out_degree"]) > 1))
            here = float(row["multiplicity"])
            check("the multiplicity is above zero", here > 0)
            first = i == 0 or rows[i - 1]["stretch"] != row["stretch"]
            want_previous = 0. if first else float(rows[i - 1]["multiplicity"])
            check("previous_multiplicity is 0 at a stretch's first node and otherwise the "
                  "multiplicity before it", close(float(row["previous_multiplicity"]), want_previous))
            check("previous_over_current is previous_multiplicity over multiplicity",
                  close(float(row["previous_over_current"]), quotient(want_previous, here)))
            place = (row["dataset"], row["label"], row["side"], row["walked"])
            at[place] = row
            if i + 1 < len(rows) and rows[i + 1]["stretch"] == row["stretch"]:
                following[place] = rows[i + 1]

    # ── the two tables against each other ────────────────────────────────────
    grouped = collections.defaultdict(list)
    for row in branches:
        grouped[(row["dataset"], row["label"], row["side"], row["walked"])].append(row)

    met = [row for row in steps if int(row["out_degree"]) > 1]
    for row in met:
        place = (row["dataset"], row["label"], row["side"], row["walked"])
        rows = grouped.get(place, [])
        check("the feature table holds out_degree rows at every step at a branch",
              len(rows) == int(row["out_degree"]))
    for place, rows in grouped.items():
        step = at.get(place)
        check("every branch in the feature table has a step at its place", step is not None)
        if step is None:
            continue
        targets = [r for r in rows if int(r["target"]) == 1]
        check("exactly one row at a branch is the target", len(targets) == 1)
        if len(targets) == 1:
            t = targets[0]
            check("the target row's edge is the edge the walk left on", t["edge"] == step["edge"])
            check("the target row's multiplicity is the walk's",
                  close(float(t["multiplicity"]), float(step["multiplicity"])))
            after = following.get(place)
            if after is not None:
                check("the target row's in_degree is the next step's",
                      t["in_degree"] == after["in_degree"])
                check("the target row's out_degree is the next step's",
                      t["out_degree"] == after["out_degree"])
        counts = [float(r["multiplicity"]) for r in rows]
        total, lowest, highest = sum(counts), min(counts), max(counts)
        previous = float(step["previous_multiplicity"])
        for r, count in zip(rows, counts):
            check("multiplicity_proportion is the multiplicity over the sum at the branch",
                  close(float(r["multiplicity_proportion"]), count / total))
            check("branch_min is the lowest multiplicity at the branch",
                  close(float(r["branch_min"]), lowest))
            check("branch_max is the highest multiplicity at the branch",
                  close(float(r["branch_max"]), highest))
            check("branch_max_over_min is branch_max over branch_min",
                  close(float(r["branch_max_over_min"]), quotient(highest, lowest)))
            check("previous_over_current is the count arrived on over the row's multiplicity",
                  close(float(r["previous_over_current"]), quotient(previous, count)))

    if summary_path.is_file():
        counted = json.loads(summary_path.read_text())
        check("as many walk rows as the summary counted steps",
              len(steps) == int(counted.get("steps", -1)))
        check("as many feature rows as the summary counted rows",
              len(branches) == int(counted.get("rows", -1)))
        print("the summary counted %s steps, %s branches, %s rows"
              % (counted.get("steps"), counted.get("branches"), counted.get("rows")))
    else:
        print("no summary at " + str(summary_path) + ", so the counts are not compared")

    # ── what the tables say, for reading ─────────────────────────────────────
    jumps = sorted(float(r["previous_over_current"]) for r in steps
                   if float(r["previous_over_current"]) > 0)
    print("sides walked %d, stretch increments %d, steps at a branch %d, branches %d"
          % (len(by_side), stretch_increments, len(met), len(grouped)))
    print("walk out_degree " + str(dict(sorted(collections.Counter(
        int(r["out_degree"]) for r in steps).items()))))
    print("walk in_degree  " + str(dict(sorted(collections.Counter(
        int(r["in_degree"]) for r in steps).items()))))
    if jumps:
        print("previous_over_current over %d steps: 1st percentile %.3f, median %.3f, 99th %.3f"
              % (len(jumps), jumps[len(jumps) // 100], jumps[len(jumps) // 2],
                 jumps[99 * len(jumps) // 100]))

    print()
    if failures:
        print("checks that failed")
        for what, rows in failures.items():
            print("  %-76s %d rows" % (what, rows))
        return 1
    print("every check passed on all %d walk rows and %d feature rows"
          % (len(steps), len(branches)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
