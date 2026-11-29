#!/usr/bin/env python3
"""Turn Sugimoto's targeted-sequence alignments into the label file label_features reads.

Sugimoto et al., PLoS Comput Biol 17(10): e1009428, 2021, ship two files that
together state where a spacer from one gut metagenome lands on a sequence
assembled from another:

    targeted_sequences/tr/targeting_hosts/protospacer.bed
        six columns: the targeted sequence, the start and end of the spacer hit
        on it, the spacer that hit there, the mapping quality bbmap gave the
        hit, and the strand. 1,331,095 lines.
    targeted_sequences/tr/tr_sequences.fasta
        those targeted sequences, 11,391 of them.
    crispr/spacers/all_spacers.clustered.removed_short.fasta
        the spacers that were mapped, 1,969,721 of them.

A labelled region is cut out of the targeted sequence: the bases before the
hit, the bases of the hit, and the bases after it, up to --flank on each side.
The three pieces concatenated are exactly one substring of that sequence, which
is what makes the region a path that exists in the graph of the run the sequence
was assembled from. The bases of the hit are taken from the targeted sequence
and not from the spacer, because bbmap was run at minid=0.93 with maxindel=1,
so the two differ on some hits and only the targeted sequence's own bases spell
a path.

The run a label belongs to is the run in the targeted sequence's name, which is
the run whose reads that sequence was assembled from and therefore the run whose
graph holds the region. It is not the run in the spacer's name: the spacer is
matched across samples, and in only 1,568 of these lines do the two agree. A
label is therefore a branch the graph of one run really has, with the path
through it decided by a spacer found in a different run. For training the branch
choice that is what is needed. Testing the whole program end to end on one run
needs the spacer and the target in that same run, which is the small set.

How many mismatches the spacer has against the bases it landed on is counted
here and written into every entry, and --max-mismatch decides which are kept.
The default is 0, which is the definition the existing labels were built under:
the spacer matches at full length with no mismatch.

Writes one JSON object, keyed by run accession, then by spacer, then a list of
labelled regions, which is what LabelReader in label_features reads:

    {"_meta": {...},
     "SRR5091460": {"SPACER_DRR127485_34_70": [{"label": "L00000001",
         "left": "...", "spacer": "...", "right": "...",
         "record": "CONTIG_SRR5091460_50:58058-106837:0-48627",
         "strand": "plus", "region": [22129, 24665],
         "mismatches": 0, "mapq": 3, "spacer_sequence": "..."}]}}

    python3 scripts/sugimoto_labels.py --dry-run
    python3 scripts/sugimoto_labels.py --top 67 --output labels_by_dataset.json
    python3 scripts/sugimoto_labels.py --output labels.json SRR5091460 DRR127476
"""
import argparse
import collections
import datetime as dt
import hashlib
import json
from pathlib import Path
import re
import sys

ACCESSION = re.compile(r"(?:SRR|ERR|DRR)\d+")
IN_NAME = re.compile(r"^(?:CONTIG|SPACER)_((?:SRR|ERR|DRR)\d+)_")
COMPLEMENT = str.maketrans("ACGT", "TGCA")
BASES = set("ACGT")


def utc():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


def digest(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def run_of(name):
    """The run accession a targeted-sequence or spacer name begins with."""
    found = IN_NAME.match(name)
    return found.group(1) if found else None


def read_fasta(path, wanted=None):
    """Read a FASTA, keeping the sequence of every name in wanted, or of all of them.

    The name is the first word of the header. Sequences come back in upper case,
    because the graph is indexed over A, C, G and T and a lower-case base would
    not be found in it.
    """
    sequences = {}
    name, pieces = None, []
    with Path(path).open() as handle:
        for line in handle:
            if line.startswith(">"):
                if name is not None and pieces:
                    sequences[name] = "".join(pieces)
                header = line[1:].split()
                name = header[0] if header else None
                if wanted is not None and name not in wanted:
                    name = None
                pieces = []
            elif name is not None and line.strip():
                pieces.append(line.strip().upper())
    if name is not None and pieces:
        sequences[name] = "".join(pieces)
    return sequences


def read_bed(path, sequences, min_flank, counts):
    """Read the alignment file and keep the lines a label can be cut from.

    A line is kept when its targeted sequence is one of the sequences that were
    shipped, when at least min_flank bases sit on each side of the hit, and when
    no line before it took the same place on the same sequence. Two spacers at
    one place give one region and therefore one set of branches, so the second
    is dropped.
    """
    by_run = collections.defaultdict(list)
    seen = set()
    with Path(path).open() as handle:
        for line in handle:
            field = line.rstrip("\n").split("\t")
            counts["lines"] += 1
            if len(field) < 6:
                counts["short_lines"] += 1
                continue
            record, start, end, spacer, mapq, strand = field[:6]
            start, end = int(start), int(end)
            run = run_of(record)
            if run is None:
                counts["no_run_in_name"] += 1
                continue
            sequence = sequences.get(record)
            if sequence is None:
                counts["sequence_not_shipped"] += 1
                continue
            if not 0 <= start < end <= len(sequence):
                counts["coordinates_outside_sequence"] += 1
                continue
            if start < min_flank or len(sequence) - end < min_flank:
                counts["flank_too_short"] += 1
                continue
            place = (record, start, end)
            if place in seen:
                counts["place_already_taken"] += 1
                continue
            seen.add(place)
            by_run[sys.intern(run)].append((sys.intern(record), start, end,
                                            sys.intern(spacer), int(mapq),
                                            strand == "-"))
            counts["kept"] += 1
    return by_run


def mismatches_against(slice_bases, spacer_bases, minus):
    """How many positions differ between the spacer and the bases it landed on.

    On the minus strand the spacer matches the other strand of the targeted
    sequence, so it is compared against the reverse complement. Lengths that
    differ mean bbmap aligned the spacer over an insertion or a deletion, and no
    position-by-position count applies; that is reported as None.
    """
    if minus:
        slice_bases = slice_bases.translate(COMPLEMENT)[::-1]
    if len(slice_bases) != len(spacer_bases):
        return None
    return sum(1 for a, b in zip(slice_bases, spacer_bases) if a != b)


def keep_matching(by_run, sequences, spacers, options, counts):
    """Keep the hits the spacer matches closely enough, and count the rest.

    Only the bases under the hit are compared here, and no flank is cut, so this
    pass is what the runs are ranked by: a run's worth is the hits it has left
    after this, and that is between 40 and 66 in 100 of its hits depending on
    the run.
    """
    kept = {}
    for run, rows in by_run.items():
        left = []
        for record, start, end, spacer, mapq, minus in rows:
            spacer_bases = spacers.get(spacer)
            if spacer_bases is None:
                counts["spacer_not_in_fasta"] += 1
                continue
            mismatches = mismatches_against(sequences[record][start:end], spacer_bases, minus)
            if mismatches is None:
                counts["aligned_length_differs"] += 1
                continue
            counts["mismatch_" + str(min(mismatches, 9))] += 1
            if mismatches > options.max_mismatch:
                counts["too_many_mismatches"] += 1
                continue
            left.append((record, start, end, spacer, mapq, minus, mismatches))
        if left:
            kept[run] = left
    return kept


def entries_of_run(rows, sequences, spacers, options, counts, numbering):
    """Build one run's labelled regions, grouped by spacer."""
    grouped = collections.defaultdict(list)
    for record, start, end, spacer, mapq, minus, mismatches in sorted(rows):
        sequence = sequences[record]
        spacer_bases = spacers[spacer]
        hit = sequence[start:end]
        begin = max(0, start - options.flank)
        finish = min(len(sequence), end + options.flank)
        left, right = sequence[begin:start], sequence[end:finish]
        if not set(left + hit + right) <= BASES:
            counts["region_holds_another_letter"] += 1
            continue
        numbering[0] += 1
        grouped[spacer].append({
            "label": "L%08d" % numbering[0],
            "left": left,
            "spacer": hit,
            "right": right,
            "record": record,
            "strand": "minus" if minus else "plus",
            "region": [begin, finish],
            "mismatches": mismatches,
            "mapq": mapq,
            "spacer_sequence": spacer_bases,
        })
        counts["labels"] += 1
        if run_of(spacer) == run_of(record):
            counts["spacer_from_the_same_run"] += 1
    return grouped


def report(counts, title):
    print()
    print(title)
    width = max(len(k) for k in counts) if counts else 1
    for key, value in counts.items():
        print("  %-*s %12d" % (width, key.replace("_", " "), value))


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("run", nargs="*", help="keep only these runs; default every run")
    parser.add_argument("--data", type=Path,
                        default=Path("F:/paper/supplementary_data/supplementary_data"),
                        help="the unpacked supplementary data")
    parser.add_argument("--output", type=Path, help="where to write the label file")
    parser.add_argument("--flank", type=int, default=1250,
                        help="bases to keep on each side of the hit")
    parser.add_argument("--min-flank", type=int, default=450,
                        help="bases that must be there on each side, or the hit is dropped")
    parser.add_argument("--max-mismatch", type=int, default=0,
                        help="positions the spacer may differ from the bases it landed on")
    parser.add_argument("--top", type=int, default=0,
                        help="keep the runs with the most hits, this many of them")
    parser.add_argument("--dry-run", action="store_true",
                        help="count everything and write nothing")
    options = parser.parse_args()

    if not options.dry_run and options.output is None:
        parser.error("--output is required unless --dry-run is given")
    if any(not ACCESSION.fullmatch(r) for r in options.run):
        parser.error("every run must be an SRR, ERR or DRR accession")
    if not 1 <= options.min_flank <= options.flank <= 100000:
        parser.error("min-flank must be at least 1 and at most flank")
    if not 0 <= options.max_mismatch <= 10:
        parser.error("max-mismatch must be between 0 and 10")
    if options.top < 0:
        parser.error("top cannot be negative")

    bed = options.data / "targeted_sequences/tr/targeting_hosts/protospacer.bed"
    targets = options.data / "targeted_sequences/tr/tr_sequences.fasta"
    spacer_file = options.data / "crispr/spacers/all_spacers.clustered.removed_short.fasta"
    for path in (bed, targets, spacer_file):
        if not path.is_file():
            parser.error("not there: " + str(path))

    print("alignments  " + str(bed))
    print("targets     " + str(targets))
    print("spacers     " + str(spacer_file))
    print("keeping %d bases on each side, dropping a hit with under %d"
          % (options.flank, options.min_flank))
    print("keeping a hit the spacer matches with at most %d mismatches" % options.max_mismatch)

    counts = collections.Counter()
    sequences = read_fasta(targets)
    print("\nread %d targeted sequences, %d bases"
          % (len(sequences), sum(len(s) for s in sequences.values())))

    by_run = read_bed(bed, sequences, options.min_flank, counts)
    report(counts, "reading " + bed.name + ":")
    print("  %-28s %12d" % ("runs with a hit left", len(by_run)))

    if options.run:
        wanted = set(options.run)
        missing = wanted - set(by_run)
        if missing:
            parser.error("no hit was kept for: " + ", ".join(sorted(missing)))
        by_run = {run: rows for run, rows in by_run.items() if run in wanted}

    wanted_spacers = {row[3] for rows in by_run.values() for row in rows}
    spacers = read_fasta(spacer_file, wanted_spacers)
    print("\nspacers needed %d, found in the spacer file %d"
          % (len(wanted_spacers), len(spacers)))

    match = collections.Counter()
    kept = keep_matching(by_run, sequences, spacers, options, match)
    report(match, "comparing every hit against the spacer that made it:")
    print("  %-28s %12d" % ("runs with a hit left", len(kept)))

    order = sorted(kept, key=lambda run: (-len(kept[run]), run))
    if options.top:
        order = order[:options.top]
    print("\nruns selected %d, hits in them %d"
          % (len(order), sum(len(kept[run]) for run in order)))

    build = collections.Counter()
    numbering = [0]
    per_run, counted, records = {}, {}, set()
    spacer_keys = 0
    for run in order:
        groups = entries_of_run(kept[run], sequences, spacers, options, build, numbering)
        spacer_keys += len(groups)
        records.update(e["record"] for v in groups.values() for e in v)
        counted[run] = sum(len(v) for v in groups.values())
        if not options.dry_run:
            per_run[run] = groups
    labels = sum(counted.values())
    report(build, "cutting the labelled regions:")
    print("  %-28s %12d" % ("runs", len([r for r in counted if counted[r]])))
    print("  %-28s %12d" % ("spacers", spacer_keys))
    print("  %-28s %12d" % ("targeted sequences", len(records)))

    if options.dry_run:
        print()
        print("%-14s %10s  %s" % ("run", "labels", "targeted sequences"))
        for run in order[:20]:
            print("%-14s %10d  %d"
                  % (run, counted[run], len({row[0] for row in kept[run]})))
        if len(order) > 20:
            print("... %d more runs" % (len(order) - 20))
        print("\nnothing written")
        return 0
    if not labels:
        print("\nno label was built, nothing written")
        return 1

    meta = {
        "built_utc": utc(),
        "source": "Sugimoto et al., PLoS Comput Biol 17(10): e1009428, 2021",
        "alignments": str(bed), "alignments_sha256": digest(bed),
        "targets": str(targets), "targets_sha256": digest(targets),
        "spacers": str(spacer_file), "spacers_sha256": digest(spacer_file),
        "flank": options.flank, "min_flank": options.min_flank,
        "max_mismatch": options.max_mismatch,
        "runs": len([r for r in counted if counted[r]]), "labels": labels,
        "spacer_keys": spacer_keys, "targeted_sequences": len(records),
        "dataset_is": "the run in the targeted sequence's name, whose graph holds the region",
    }
    # One run at a time, so the whole file is never held in memory at once. Only
    # the braces and the commas between runs are written here; every run's own
    # object goes through json.dumps.
    temp = options.output.with_name(options.output.name + ".tmp")
    with temp.open("w") as out:
        out.write("{\n")
        out.write(' "_meta": ' + json.dumps(meta, indent=1, sort_keys=True))
        for run in order:
            if not per_run[run]:
                continue
            out.write(",\n " + json.dumps(run) + ": "
                      + json.dumps(per_run[run], indent=1, sort_keys=True))
        out.write("\n}\n")
    temp.replace(options.output)
    size = options.output.stat().st_size
    print("\nwrote %d labels for %d runs into %s, %.1f MB"
          % (labels, meta["runs"], options.output, size / 1e6))
    return 0


if __name__ == "__main__":
    sys.exit(main())
