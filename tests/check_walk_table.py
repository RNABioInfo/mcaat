#!/usr/bin/env python3
"""Check a walk table against the feature table written beside it.

label_features --walk writes one row per step of the reference path. Every
number in that row can be checked against the rows around it and against the
feature table, without the graph and without the label file:

  one row per step, numbered from 0 with no gap, one base walked per step
  at_branch set exactly where out_degree is above 1
  a multiplicity above zero on every step
  ratio_previous and ratio_next the quotients of the multiplicities of the
      steps either side, and 0 at the first and last step of a stretch, where
      the walk lost the reference path and picked it up again further on and
      the two nodes are not neighbours
  every step at a branch matched by exactly out_degree rows of the feature
      table at the same label, side and bases walked, exactly one of them the
      target
  every branch in the feature table matched by a step at its place
  as many rows as the run's summary counted steps

Ratios are compared on their relative difference, because the tables are
written to six significant digits and a ratio in the hundreds carries no more
than that.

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
                "node", "edge", "multiplicity", "out_degree", "in_degree", "at_branch",
                "ratio_previous", "ratio_next"]
BRANCH_COLUMNS = ["dataset", "label", "spacer_key", "side", "walked", "node", "edge",
                  "multiplicity", "target"]


def table(path):
    with Path(path).open() as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if not rows:
        raise SystemExit("no rows in " + str(path))
    return rows


def close(got, want):
    return abs(got - want) <= 1e-5 * max(1., abs(want))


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
    if list(steps[0].keys()) != STEP_COLUMNS:
        print("the walk table's columns are not the expected ones:")
        print("  " + " ".join(steps[0].keys()))
        return 1
    if list(branches[0].keys())[:9] != BRANCH_COLUMNS:
        print("the feature table's first nine columns are not the expected ones:")
        print("  " + " ".join(list(branches[0].keys())[:9]))
        return 1

    # ── the steps of one side, in the order the walk took them ───────────────
    by_side = collections.OrderedDict()
    for row in steps:
        by_side.setdefault((row["dataset"], row["label"], row["side"]), []).append(row)

    stretch_increments = 0
    for rows in by_side.values():
        stretch_increments += int(rows[-1]["stretch"])
        for i, row in enumerate(rows):
            check("step numbers run from 0 with no gap", int(row["step"]) == i)
            check("at_branch is set exactly where out_degree is above 1",
                  (int(row["at_branch"]) == 1) == (int(row["out_degree"]) > 1))
            check("the multiplicity is above zero", float(row["multiplicity"]) > 0)
            here = float(row["multiplicity"])
            before = i and int(rows[i - 1]["stretch"]) == int(row["stretch"])
            after = i + 1 < len(rows) and int(rows[i + 1]["stretch"]) == int(row["stretch"])
            if before:
                check("one base walked per step inside a stretch",
                      int(row["walked"]) - int(rows[i - 1]["walked"]) == 1)
            want_previous = here / float(rows[i - 1]["multiplicity"]) if before else 0.
            want_next = here / float(rows[i + 1]["multiplicity"]) if after else 0.
            check("ratio_previous is the quotient of the two multiplicities",
                  close(float(row["ratio_previous"]), want_previous))
            check("ratio_next is the quotient of the two multiplicities",
                  close(float(row["ratio_next"]), want_next))

    # ── the two tables against each other ────────────────────────────────────
    at = collections.defaultdict(list)
    for row in branches:
        at[(row["dataset"], row["label"], row["side"], row["walked"])].append(row)
    met = [row for row in steps if int(row["out_degree"]) > 1]
    for row in met:
        place = (row["dataset"], row["label"], row["side"], row["walked"])
        rows = at.get(place, [])
        check("the feature table holds out_degree rows at every step at a branch",
              len(rows) == int(row["out_degree"]))
        if len(rows) == int(row["out_degree"]):
            check("exactly one of those rows is the target",
                  sum(int(r["target"]) for r in rows) == 1)
    places = {(r["dataset"], r["label"], r["side"], r["walked"]) for r in met}
    for place in at:
        check("every branch in the feature table has a step at its place", place in places)

    if summary_path.is_file():
        counted = json.loads(summary_path.read_text())
        check("as many rows as the summary counted steps",
              len(steps) == int(counted.get("steps", -1)))
        print("the summary counted %s steps, %s branches, %s rows"
              % (counted.get("steps"), counted.get("branches"), counted.get("rows")))
    else:
        print("no summary at " + str(summary_path) + ", so the step count is not compared")

    # ── what the table says, for reading ─────────────────────────────────────
    multiplicity = sorted(float(r["multiplicity"]) for r in steps)
    jumps = sorted(float(r["ratio_next"]) for r in steps if float(r["ratio_next"]) > 0)
    print("sides walked %d, stretch increments %d, steps at a branch %d"
          % (len(by_side), stretch_increments, len(met)))
    print("multiplicity: lowest %g, median %g, highest %g"
          % (multiplicity[0], multiplicity[len(multiplicity) // 2], multiplicity[-1]))
    print("out_degree " + str(dict(sorted(collections.Counter(
        int(r["out_degree"]) for r in steps).items()))))
    print("in_degree  " + str(dict(sorted(collections.Counter(
        int(r["in_degree"]) for r in steps).items()))))
    if jumps:
        print("ratio_next over %d steps: 1st percentile %.3f, median %.3f, 99th %.3f"
              % (len(jumps), jumps[len(jumps) // 100], jumps[len(jumps) // 2],
                 jumps[99 * len(jumps) // 100]))

    print()
    if failures:
        print("checks that failed")
        for what, rows in failures.items():
            print("  %-60s %d rows" % (what, rows))
        return 1
    print("every check passed on all %d rows" % len(steps))
    return 0


if __name__ == "__main__":
    sys.exit(main())
