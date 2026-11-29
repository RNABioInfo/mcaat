#!/usr/bin/env python3
"""One run at a time: download the reads, build the k=23 graph, delete the reads,
write the feature table.

Every run accession named in the label file gets one folder under --root, named
by that accession:

    <root>/<ACCESSION>/
        reads/      ena.json, reads.json, the FASTQ files while they are needed
        lib/        the binary read library buildlib writes, deleted with the FASTQ
        graph/      graph.sdbg_info and graph.sdbg.N, k=23
        features/   <ACCESSION>.tsv and <ACCESSION>.tsv.summary.json, the rows
                    at the branches, and <ACCESSION>.walk.tsv, one row per step
                    of the reference path
        logs/       one log per stage, with the exact command beside it
        run.json    which stages ran, the binaries' SHA-256, the graph's extent

The four stages run in the order written above. The FASTQ files are deleted as
soon as the graph is validated, before label_features reads the graph, so the
peak disk cost of a run is its FASTQ plus its binary read library and nothing
more.

Runs are ordered by how many labelled regions the label file holds for them,
most first, because a run with more labelled regions yields more branches per
gigabyte downloaded.

A run whose feature table is already written is skipped. A run whose graph is
already there and validates is not downloaded again. Deleting the reads
therefore does not stop the batch from being restarted.

Only Python's standard library, curl, and the repository's mcaat and
label_features are required. ENA API:
https://ena-docs.readthedocs.io/en/latest/retrieval/programmatic-access/file-reports.html

    python3 scripts/ml_batch.py --labels /vol/d/data/ml/labels_by_dataset.json
    python3 scripts/ml_batch.py --labels ... SRR5091460 DRR127476
    python3 scripts/ml_batch.py --labels ... --limit 5
    python3 scripts/ml_batch.py --labels ... --dry-run
"""
import argparse
import csv
import datetime as dt
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import signal
import subprocess
import sys
import time
from urllib.parse import urlencode, urlparse

HERE = Path(__file__).resolve().parent
GIB = 1024 ** 3
ACCESSION = re.compile(r"(?:SRR|ERR|DRR)\d+")
FASTQ_NAME = re.compile(r"(?:SRR|ERR|DRR)\d+(?:_[123])?\.fastq\.gz")
METRICS = ["run", "stage", "started_utc", "wall_seconds", "user_cpu_seconds",
           "system_cpu_seconds", "peak_rss_mib", "exit_code", "log"]
SUMMARY = ["run", "status", "fastq_gib", "graph_edges", "entries", "entries_mapped",
           "sides_mapped", "sides_empty", "branches", "branches_skipped",
           "positives", "negatives", "rows", "detail"]


def utc():
    return dt.datetime.now(dt.timezone.utc).isoformat(timespec="seconds")


def digest(path, kind="sha256"):
    h = hashlib.new(kind)
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def write_json(path, data):
    path = Path(path)
    temp = path.with_name(path.name + ".tmp")
    temp.write_text(json.dumps(data, indent=2, sort_keys=True) + "\n")
    temp.replace(path)


def append_tsv(path, fields, row):
    new = not Path(path).exists()
    with Path(path).open("a", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        if new:
            w.writeheader()
        w.writerow(row)


def free_space(path, minimum):
    free = shutil.disk_usage(path).free
    if free < minimum:
        raise RuntimeError("only %.1f GiB free; need %.1f GiB" % (free / GIB, minimum / GIB))


# -- the label file ----------------------------------------------------------

def datasets_in(labels):
    """Every run accession the label file names, with its number of labelled regions.

    The file is an object whose keys are run accessions, each holding an object
    keyed by spacer, each of those holding a list of labelled regions. A key
    that begins with an underscore carries metadata and is not a dataset.
    """
    root = json.loads(Path(labels).read_text())
    if not isinstance(root, dict):
        raise ValueError("label file is not a JSON object: " + str(labels))
    found = []
    for name, body in root.items():
        if name.startswith("_") or not isinstance(body, dict):
            continue
        if not ACCESSION.fullmatch(name):
            print("label file names " + name + ", which is not an SRR, ERR or DRR "
                  "accession; skipped", flush=True)
            continue
        regions = sum(len(v) for v in body.values() if isinstance(v, list))
        if regions:
            found.append((name, regions))
    found.sort(key=lambda pair: (-pair[1], pair[0]))
    return found


# -- stage 1, the reads ------------------------------------------------------

def ena_report(run, folder):
    """What ENA says this run's FASTQ files are. Asked once, then read from disk."""
    report = Path(folder) / "ena.json"
    if report.exists():
        return json.loads(report.read_text())
    url = "https://www.ebi.ac.uk/ena/portal/api/filereport?" + urlencode({
        "accession": run, "result": "read_run", "format": "json",
        "fields": "run_accession,fastq_ftp,fastq_md5,fastq_bytes"})
    result = subprocess.run(["curl", "--fail", "--location", "--silent", "--show-error",
                             "--retry", "5", "--retry-delay", "5", "--connect-timeout", "30",
                             url], check=True, stdout=subprocess.PIPE, text=True)
    return json.loads(result.stdout)


def planned_files(run, folder):
    """Check the file report before anything is fetched, and return one entry per file."""
    records = ena_report(run, folder)
    if len(records) != 1 or records[0].get("run_accession") != run:
        raise ValueError("ENA returned no unique matching run: " + run)
    r = records[0]
    urls, hashes, sizes = (r.get(k, "").split(";")
                           for k in ("fastq_ftp", "fastq_md5", "fastq_bytes"))
    if not urls[0] or not len(urls) == len(hashes) == len(sizes):
        raise ValueError("ENA has no complete FASTQ file report for " + run)
    entries = []
    for url, checksum, size in zip(urls, hashes, sizes):
        url = "https://" + url.removeprefix("ftp://").removeprefix("https://")
        parsed = urlparse(url)
        name = Path(parsed.path).name
        if parsed.hostname != "ftp.sra.ebi.ac.uk" or not FASTQ_NAME.fullmatch(name):
            raise ValueError("unexpected ENA FASTQ location: " + url)
        if not name.startswith(run + ".") and not name.startswith(run + "_"):
            raise ValueError("FASTQ accession differs from the requested run: " + name)
        if not re.fullmatch(r"[0-9a-fA-F]{32}", checksum) or int(size) <= 0:
            raise ValueError("invalid ENA checksum or size for " + name)
        entries.append({"url": url, "md5": checksum.lower(), "bytes": int(size),
                        "path": str(Path(folder) / name)})
    if len({e["path"] for e in entries}) != len(entries):
        raise ValueError("ENA lists the same FASTQ file twice for " + run)
    return records, entries


def fetch_reads(run, folder, reserve):
    """Download every FASTQ file of one run and check each against its ENA MD5.

    A file already on disk is accepted only if its size and its MD5 both match.
    A download that stopped part way is continued from the byte it reached.
    """
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    records, entries = planned_files(run, folder)
    write_json(folder / "ena.json", records)
    for e in entries:
        dest = Path(e["path"])
        if dest.exists():
            if dest.stat().st_size == e["bytes"] and digest(dest, "md5") == e["md5"]:
                print("MD5 verified, already there: " + dest.name, flush=True)
                continue
            raise ValueError("a file of this name is there and fails its checksum: " + str(dest))
        partial = dest.with_name(dest.name + ".part")
        for attempt in (1, 2, 3):
            fetched = partial.stat().st_size if partial.exists() else 0
            free_space(folder, reserve + max(0, e["bytes"] - fetched))
            print("%s: downloading %s, %.2f GiB, attempt %d"
                  % (run, dest.name, e["bytes"] / GIB, attempt), flush=True)
            result = subprocess.run([
                "curl", "--fail", "--location", "--silent", "--show-error",
                "--retry", "5", "--retry-delay", "5", "--retry-connrefused",
                "--connect-timeout", "30", "--speed-limit", "1024", "--speed-time", "120",
                "--continue-at", "-", "--output", str(partial),
                "--write-out",
                "HTTP %{http_code}; downloaded %{size_download} bytes; %{speed_download} bytes/s\n",
                e["url"]])
            if partial.exists() and partial.stat().st_size == e["bytes"] \
                    and digest(partial, "md5") == e["md5"]:
                partial.replace(dest)
                print("MD5 verified: " + dest.name, flush=True)
                break
            # curl reported success, or the file on disk is already long enough,
            # and the checksum still differs. Continuing cannot repair that, so
            # what was fetched is moved aside and the file is fetched again from
            # its first byte.
            if result.returncode == 0 or result.returncode in (33, 36) or \
                    (partial.exists() and partial.stat().st_size >= e["bytes"]):
                if partial.exists():
                    partial.rename(partial.with_name(partial.name + ".bad-%d" % time.time_ns()))
            if attempt == 3:
                raise RuntimeError("download or checksum failed three times; what was "
                                   "fetched is kept: " + str(partial))
        e["verified_utc"] = utc()
    write_json(folder / "reads.json", entries)
    return sum(e["bytes"] for e in entries)


def library_config(reads_folder, destination):
    """Write the read-library configuration buildlib reads.

    A pair of files named _1 and _2 is declared as one paired library. Any other
    file is declared on its own.
    """
    entries = json.loads((Path(reads_folder) / "reads.json").read_text())
    paths = [Path(e["path"]).resolve() for e in entries]
    if any(not p.is_file() or re.search(r"\s", str(p)) for p in paths):
        raise ValueError("every read file must be there and its path must hold no whitespace")
    by_name = {p.name: p for p in paths}
    used, lines = set(), []
    for p in paths:
        if p.name.endswith("_1.fastq.gz"):
            mate = by_name.get(p.name.replace("_1.fastq.gz", "_2.fastq.gz"))
            if mate:
                lines += ["# paired reads", "pe " + str(p) + " " + str(mate)]
                used.update((p, mate))
    for p in paths:
        if p not in used:
            lines += ["# single reads", "se " + str(p)]
    Path(destination).write_text("\n".join(lines) + "\n")


# -- stage 3, the graph ------------------------------------------------------

def graph_info(prefix):
    """Check that every bucket's extent matches the shard files on disk.

    The metadata states, per bucket, which shard it sits in and how many items
    it holds. Multiplying those counts out gives the byte length each shard must
    have. A shard that is shorter has been cut off, and a graph read from it
    hands back multiplicities that were never computed. Nothing here loads the
    graph into memory.
    """
    prefix = Path(prefix)
    meta = Path(str(prefix) + ".sdbg_info")
    with meta.open() as f:
        headers = {}
        for expected in ("k", "words_per_tip_label", "num_buckets", "num_files"):
            name, value = f.readline().split()
            if name != expected:
                raise ValueError("invalid graph header: " + str(meta))
            headers[name] = int(value)
        if headers["k"] != 23 or not 0 < headers["num_files"] <= 4096:
            raise ValueError("expected a complete k=23 graph: " + str(prefix))
        if headers["words_per_tip_label"] != 2 or not 0 < headers["num_buckets"] <= 65536:
            raise ValueError("unexpected graph layout: " + str(prefix))
        offsets, seen, items, rows = {}, set(), 0, 0
        for line in f:
            bucket, fid, start, count, tips, large = map(int, line.split())
            rows += 1
            if bucket == 2 ** 64 - 1 and fid == 2 ** 64 - 1:
                continue
            if not (0 <= bucket < headers["num_buckets"] and 0 <= fid < headers["num_files"]):
                raise ValueError("invalid bucket or file id")
            if bucket in seen or min(start, count, tips, large) < 0 or max(tips, large) > count:
                raise ValueError("invalid graph bucket")
            if start != offsets.get(fid, 0):
                raise ValueError("noncontiguous graph shard")
            seen.add(bucket)
            # SdbgItem and mul_t are uint16_t; tip-label words are uint32_t.
            offsets[fid] = start + 2 * count + 2 * large \
                + 4 * headers["words_per_tip_label"] * tips
            items += count
        if rows != headers["num_buckets"] or not items:
            raise ValueError("truncated or empty graph metadata")
    shards = {}
    for fid, size in offsets.items():
        path = Path(str(prefix) + ".sdbg." + str(fid))
        st = path.stat()
        if st.st_size != size:
            raise ValueError("incomplete graph shard: " + str(path))
        shards[path.name] = [st.st_size, st.st_mtime_ns]
    return {"prefix": str(prefix.resolve()), "k": 23, "items": items,
            "metadata_sha256": digest(meta), "shards_size_mtime": shards}


def existing_graph(sample):
    prefix = sample / "graph" / "graph"
    if Path(str(prefix) + ".sdbg_info").exists():
        return graph_info(prefix)
    return None


# -- running one stage -------------------------------------------------------

ACTIVE_PID = None


def interrupt(signum, frame):
    """Pass the interruption to the stage that is running and keep its partial output."""
    if ACTIVE_PID is not None:
        try:
            os.killpg(ACTIVE_PID, signum)
        except ProcessLookupError:
            pass
    raise KeyboardInterrupt


def run_stage(command, logs, metrics, run, stage):
    """Run one stage with no wall-clock limit and record its own CPU and memory use."""
    global ACTIVE_PID
    command = [str(x) for x in command]
    log_path = Path(logs) / (stage + ".log")
    (Path(logs) / (stage + ".command.txt")).write_text(shlex.join(command) + "\n")
    started, stamp = time.monotonic(), utc()
    interrupted = False
    with log_path.open("w") as log:
        child = subprocess.Popen(command, stdout=log, stderr=subprocess.STDOUT,
                                 start_new_session=True)
        ACTIVE_PID = child.pid
        try:
            _, status, usage = os.wait4(child.pid, 0)
        except KeyboardInterrupt:
            interrupted = True
            _, status, usage = os.wait4(child.pid, 0)
        finally:
            ACTIVE_PID = None
        code = os.waitstatus_to_exitcode(status)
    peak = usage.ru_maxrss / (1024 ** 2 if sys.platform == "darwin" else 1024)
    append_tsv(metrics, METRICS, dict(run=run, stage=stage, started_utc=stamp,
                                      wall_seconds=round(time.monotonic() - started, 1),
                                      user_cpu_seconds=round(usage.ru_utime, 1),
                                      system_cpu_seconds=round(usage.ru_stime, 1),
                                      peak_rss_mib=round(peak, 1), exit_code=code,
                                      log=str(log_path)))
    if interrupted:
        raise KeyboardInterrupt
    if code:
        raise RuntimeError("%s exited %d; see %s" % (stage, code, log_path))


# -- one run, all four stages ------------------------------------------------

def build_graph(sample, options, logs, metrics):
    """Download the reads, build the graph from them, then delete the reads.

    The graph is built under graph.partial and renamed to graph only once its
    shards match its metadata, so a graph folder that is there is a graph that
    was finished.
    """
    reads, lib = sample / "reads", sample / "lib"
    partial = sample / "graph.partial"
    if (sample / "graph").exists():
        # No graph.sdbg_info, so whatever is in there is not a graph this batch
        # can read. It is left where it is, because deleting a folder that may
        # hold a graph built by hand is not this script's decision, and the
        # download would otherwise run for hours before the rename failed.
        raise ValueError("a graph folder with no graph.sdbg_info is in the way: "
                         + str(sample / "graph"))
    if partial.exists():
        print("%s: removing an unfinished graph build at %s" % (sample.name, partial), flush=True)
        shutil.rmtree(partial)
    fastq_bytes = fetch_reads(sample.name, reads, int(options.min_free_gb * GIB))
    # The binary read library holds the same reads without compression, so the
    # space it takes is a multiple of the FASTQ that was just fetched.
    free_space(sample, int(options.min_free_gb * GIB) + 3 * fastq_bytes)
    if lib.exists():
        shutil.rmtree(lib)
    lib.mkdir()
    partial.mkdir()
    library_config(reads, lib / "reads.lib")
    run_stage([options.mcaat, "buildlib", lib / "reads.lib", lib / "reads"],
              logs, metrics, sample.name, "build_read_library")
    run_stage([options.mcaat, "read2sdbg", "--read_lib_file", lib / "reads",
               "--output_prefix", partial / "graph",
               "--host_mem", int(options.ram_gb * GIB),
               "--num_cpu_threads", options.threads, "-k", 23, "-m", 1],
              logs, metrics, sample.name, "build_graph")
    graph_info(partial / "graph")
    partial.rename(sample / "graph")
    graph = graph_info(sample / "graph" / "graph")
    if not options.keep_reads:
        # The reads go here, the binary read library with them: that library is
        # the same reads in another format and is larger than the FASTQ.
        # ena.json and reads.json stay behind, which is the record of what was
        # fetched and of the MD5 each file matched.
        for path in sorted(reads.glob("*.fastq.gz")):
            print("%s: deleting %s, %.2f GiB"
                  % (sample.name, path.name, path.stat().st_size / GIB), flush=True)
            path.unlink()
        shutil.rmtree(lib)
    return graph, fastq_bytes


def process(sample, regions, options, logs, metrics, binaries):
    """Bring one run from nothing to a feature table, skipping what is already done."""
    sample.mkdir(parents=True, exist_ok=True)
    stage_logs = sample / "logs"
    stage_logs.mkdir(exist_ok=True)
    features = sample / "features"
    features.mkdir(exist_ok=True)
    table = features / (sample.name + ".tsv")
    counts_path = Path(str(table) + ".summary.json")

    if table.exists() and table.stat().st_size and not options.rerun:
        counts = json.loads(counts_path.read_text()) if counts_path.exists() else {}
        return dict(counts, run=sample.name, status="DONE_ALREADY",
                    detail="the feature table is already written")

    record = {"run": sample.name, "labelled_regions": regions, "started_utc": utc(),
              "status": "running", "binaries": binaries, "lookahead": options.lookahead,
              "probe_nodes": options.probe_nodes, "both_sides": bool(options.both_sides),
              "threads": options.threads}
    write_json(sample / "run.json", record)
    try:
        graph = existing_graph(sample)
        fastq_bytes = 0
        if graph is None:
            graph, fastq_bytes = build_graph(sample, options, stage_logs, metrics)
        else:
            print("%s: the graph is already built, %d edges" % (sample.name, graph["items"]),
                  flush=True)
        record.update(graph=graph, fastq_bytes=fastq_bytes)
        write_json(sample / "run.json", record)

        command = [options.label_features, "--graph", graph["prefix"],
                   "--labels", options.labels, "--dataset", sample.name,
                   "--output", table, "--lookahead", options.lookahead,
                   "--probe-nodes", options.probe_nodes,
                   "--threads", options.threads]
        if not options.no_walk:
            command += ["--walk", features / (sample.name + ".walk.tsv")]
        if options.both_sides:
            command.append("--both-sides")
        run_stage(command, stage_logs, metrics, sample.name, "label_features")
        if not (table.exists() and table.stat().st_size):
            raise RuntimeError("label_features wrote no table; see "
                               + str(stage_logs / "label_features.log"))
        counts = json.loads(counts_path.read_text()) if counts_path.exists() else {}
        if graph_info(graph["prefix"]) != graph:
            raise ValueError("the graph changed while the features were being collected")
        record.update(status="complete", finished_utc=utc(), counts=counts)
        write_json(sample / "run.json", record)
        return dict(counts, run=sample.name,
                    status="DONE" if int(counts.get("rows", 0) or 0) else "NO_ROWS",
                    fastq_gib=round(fastq_bytes / GIB, 2), graph_edges=graph["items"],
                    detail=str(table))
    except BaseException as error:
        record.update(status="interrupted" if isinstance(error, KeyboardInterrupt) else "failed",
                      error=str(error), finished_utc=utc())
        write_json(sample / "run.json", record)
        raise


def combine(root, runs, destination, suffix=".tsv"):
    """Write every per-run table into one, with the header once."""
    tables = [root / name / "features" / (name + suffix) for name, _ in runs]
    tables = [t for t in tables if t.exists() and t.stat().st_size]
    rows = 0
    if not tables:
        return rows, tables
    with Path(destination).open("w") as out:
        for index, table in enumerate(tables):
            with table.open() as handle:
                header = handle.readline()
                if index == 0:
                    out.write(header)
                for line in handle:
                    out.write(line)
                    rows += 1
    return rows, tables


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("run", nargs="*",
                        help="runs to process; default every run in the label file")
    parser.add_argument("--labels", type=Path, required=True,
                        help="labels_by_dataset.json; its keys are the run accessions")
    parser.add_argument("--root", type=Path, default=Path("/vol/d/data/ml"))
    parser.add_argument("--mcaat", type=Path, default=HERE.parent / "build/mcaat")
    parser.add_argument("--label-features", type=Path,
                        default=HERE.parent / "build/label_features")
    parser.add_argument("--threads", type=int, default=28,
                        help="cores for the graph build and for collecting the features")
    parser.add_argument("--ram-gb", type=float, default=192,
                        help="graph-build memory budget in GiB")
    parser.add_argument("--min-free-gb", type=float, default=50,
                        help="free space to keep in reserve")
    parser.add_argument("--lookahead", type=int, default=300,
                        help="bases probed ahead of a neighbour")
    parser.add_argument("--probe-nodes", type=int, default=2000,
                        help="nodes one probe may visit")
    parser.add_argument("--both-sides", action="store_true",
                        help="drop a labelled region that maps on one side only")
    parser.add_argument("--no-walk", action="store_true",
                        help="write the rows at the branches only, not the steps of the path")
    parser.add_argument("--limit", type=int, default=0, help="process at most this many runs")
    parser.add_argument("--keep-reads", action="store_true",
                        help="keep the FASTQ and the binary read library after the graph is built")
    parser.add_argument("--rerun", action="store_true",
                        help="collect features again where a table is already written")
    parser.add_argument("--dry-run", action="store_true")
    options = parser.parse_args()

    options.root = options.root.resolve()
    options.labels = options.labels.resolve()
    options.mcaat = options.mcaat.resolve()
    options.label_features = options.label_features.resolve()
    if not options.labels.is_file():
        parser.error("no label file at " + str(options.labels))
    if any(not ACCESSION.fullmatch(r) for r in options.run):
        parser.error("every run must be an SRR, ERR or DRR accession")
    if not 1 <= options.threads <= 1024 or options.ram_gb <= 1 or options.min_free_gb < 0:
        parser.error("invalid resource settings")
    if not 1 <= options.lookahead <= 100000 or not 1 <= options.probe_nodes <= 10 ** 7:
        parser.error("invalid lookahead or probe-node limit")
    if options.limit < 0:
        parser.error("limit cannot be negative")

    runs = datasets_in(options.labels)
    if options.run:
        wanted = set(options.run)
        missing = wanted - {name for name, _ in runs}
        if missing:
            parser.error("the label file holds no labelled region for: "
                         + ", ".join(sorted(missing)))
        runs = [pair for pair in runs if pair[0] in wanted]
    if not runs:
        parser.error("the label file names no run with a labelled region")
    if options.limit:
        runs = runs[:options.limit]

    print("label file " + str(options.labels))
    print("runs %d, labelled regions %d" % (len(runs), sum(n for _, n in runs)))
    print("root " + str(options.root))

    if options.dry_run:
        print()
        print("%-14s %10s  %s" % ("run", "regions", "what is left to do"))
        for name, regions in runs:
            sample = options.root / name
            table = sample / "features" / (name + ".tsv")
            if table.exists() and table.stat().st_size and not options.rerun:
                todo = "nothing, the table is written"
            elif (sample / "graph" / "graph.sdbg_info").exists():
                todo = "collect the features from the graph that is there"
            else:
                todo = "download, build the graph, delete the reads, collect the features"
            print("%-14s %10d  %s" % (name, regions, todo))
        return 0

    for binary in (options.mcaat, options.label_features):
        if not binary.is_file() or not os.access(binary, os.X_OK):
            parser.error("not an executable: " + str(binary))
    probe = subprocess.run([str(options.label_features), "--help"], text=True,
                           capture_output=True)
    if "--graph" not in (probe.stdout + probe.stderr):
        parser.error("this label_features does not take --graph; rebuild it")
    options.root.mkdir(parents=True, exist_ok=True)
    binaries = {"mcaat": digest(options.mcaat),
                "label_features": digest(options.label_features),
                "labels": digest(options.labels)}

    for signum in (signal.SIGINT, signal.SIGTERM):
        signal.signal(signum, interrupt)

    logs_root = options.root / "_logs"
    logs_root.mkdir(exist_ok=True)
    with (logs_root / "batch.lock").open("a+") as lock:
        try:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError:
            parser.error("another batch is already using " + str(options.root))
        logs = logs_root / dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%d_%H-%M-%S")
        logs.mkdir()
        metrics = logs / "measurements.tsv"
        settings = {k: str(v) if isinstance(v, Path) else v for k, v in vars(options).items()}
        settings["binaries"] = binaries
        write_json(logs / "configuration.json", settings)
        failures = 0
        for index, (name, regions) in enumerate(runs, 1):
            print("\n=== [%d/%d] %s, %d labelled regions" % (index, len(runs), name, regions),
                  flush=True)
            try:
                row = process(options.root / name, regions, options, logs, metrics, binaries)
            except KeyboardInterrupt:
                append_tsv(logs / "summary.tsv", SUMMARY,
                           dict(run=name, status="INTERRUPTED", detail="partial output kept"))
                print("interrupted; partial output kept", flush=True)
                return 130
            except Exception as error:
                failures += 1
                row = dict(run=name, status="FAILED", detail=str(error))
            append_tsv(logs / "summary.tsv", SUMMARY, row)
            print("%s: %s; regions mapped %s of %s; branches %s; rows %s"
                  % (name, row["status"], row.get("entries_mapped", "-"),
                     row.get("entries", "-"), row.get("branches", "-"),
                     row.get("rows", "-")), flush=True)

        rows, tables = combine(options.root, runs, options.root / "features_all.tsv")
        print("\n%d rows from %d runs in %s"
              % (rows, len(tables), options.root / "features_all.tsv"))
        if not options.no_walk:
            steps, walked = combine(options.root, runs, options.root / "walk_all.tsv",
                                    ".walk.tsv")
            print("%d steps from %d runs in %s"
                  % (steps, len(walked), options.root / "walk_all.tsv"))
        print("per run: " + str(logs / "summary.tsv"))
        print("timings: " + str(metrics))
        return int(failures > 0)


if __name__ == "__main__":
    sys.exit(main())
