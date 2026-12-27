#!/usr/bin/env bash
# Measures run time and memory of mcaat on an existing graph for several thread counts.
# Writes one CSV row per run: threads,run,elapsed_s,max_rss_kb,cycles
set -euo pipefail

usage() {
    cat <<EOF
Usage: $0 --binary PATH --graph PATH --threads LIST -o OUTCSV [--runs N]

Options:
    --binary PATH     Path to the mcaat program
    --graph PATH      Folder or path prefix of an existing graph
    --threads LIST    Comma-separated thread counts, for example 1,4,8,24
    --runs N          Number of runs per thread count (default: 3)
    -o OUTCSV         Output CSV file (overwritten)
    -h, --help        Show this message

Needs GNU time as /usr/bin/time.
EOF
}

fail() {
    echo "Error: $1" >&2
    usage >&2
    exit 1
}

binary="" graph="" threads_list="" runs=3 outcsv=""

while [[ $# -gt 0 ]]; do
    case "$1" in
        -h | --help)
            usage
            exit 0
            ;;
        --binary | --graph | --threads | --runs | -o)
            [[ $# -ge 2 ]] || fail "Missing value for $1"
            case "$1" in
                --binary) binary="$2" ;;
                --graph) graph="$2" ;;
                --threads) threads_list="$2" ;;
                --runs) runs="$2" ;;
                -o) outcsv="$2" ;;
            esac
            shift 2
            ;;
        *) fail "Unknown argument: $1" ;;
    esac
done

if [[ -z "$binary" || -z "$graph" || -z "$threads_list" || -z "$outcsv" ]]; then
    fail "--binary, --graph, --threads and -o are required"
fi

[[ -x /usr/bin/time ]] || fail "GNU time is not installed as /usr/bin/time"

workdir="$(mktemp -d)"
trap 'rm -rf "$workdir"' EXIT

mkdir -p "$(dirname "$outcsv")"
echo "threads,run,elapsed_s,max_rss_kb,cycles" > "$outcsv"

IFS=',' read -r -a thread_counts <<< "$threads_list"
for threads in "${thread_counts[@]}"; do
    for ((run = 1; run <= runs; run++)); do
        echo "Running threads=$threads run=$run"
        outdir="$workdir/${threads}_${run}"
        # Without --autoclean false the program deletes cycles.txt at the end.
        /usr/bin/time -f "%e %M" -o "$workdir/time.txt" \
            "$binary" --graph "$graph" --threads "$threads" --output-folder "$outdir" \
            --autoclean false > "$workdir/log.txt"
        read -r elapsed rss_kb < "$workdir/time.txt"
        # The file has one line per cycle.
        cycles=$(wc -l < "$outdir/cycles.txt")
        echo "$threads,$run,$elapsed,$rss_kb,$cycles" >> "$outcsv"
        rm -rf "$outdir"
    done
done

echo "Done. Results at: $outcsv"
