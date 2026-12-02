#!/usr/bin/env bash
# Run the ml method on every COPSAC sample, and the old evidence method beside
# it, from the same seeds with the same binary, so that evaluate_target_region.py
# scores the two side by side. The old method runs with the settings of the
# evidence19 support stage (run_evidence19_stages.sh); ml takes the same flank,
# contig and beam limits and nothing else from it.
#
# Writes only new folders per sample (existing folders are read, never changed):
#   SRR*/<LABEL>_old/  SRR*/<LABEL>_ml/  and their .log files
#
# Usage:
#   MCAAT=/path/to/build/mcaat MODEL=/path/to/model.txt bash run_ml_copsac.sh              # all samples
#   MCAAT=/path/to/build/mcaat MODEL=/path/to/model.txt bash run_ml_copsac.sh SRR14017565  # named samples
# Settings (environment): ROOT=/vol/d/data/copsac THREADS=28 LABEL=bm SEEDS=evidence19_seeds
# Resumable: completed runs are skipped; an incomplete folder is renamed to
# *.incomplete.<time> and that run is started again.
set -uo pipefail
MCAAT=${MCAAT:?set MCAAT to build/mcaat}
MODEL=${MODEL:?set MODEL to the model.txt written by train_branch_model.py}
ROOT=${ROOT:-/vol/d/data/copsac}
THREADS=${THREADS:-28}
LABEL=${LABEL:-bm}
SEEDS=${SEEDS:-evidence19_seeds}

field() { python3 -c 'import json,sys; print(json.load(open(sys.argv[1])).get(sys.argv[2], ""))' "$1" "$2" 2>/dev/null; }
complete() { [[ -f $1 && $(field "$1" status) == complete ]]; }
stamp() { date '+%F %T'; }

"$MCAAT" phage-curate --help 2>&1 | grep -q -- '--branch-model' \
  || { echo "$MCAAT has no ml method; rebuild it. Stop."; exit 1; }
[[ -f $MODEL && -f $(dirname "$MODEL")/model_check.tsv ]] \
  || { echo "$MODEL, or the model_check.tsv beside it, is missing. Stop."; exit 1; }
"$MCAAT" phage-curate --self-test || { echo "self-test failed. Stop."; exit 1; }

if (( $# )); then dirs=(); for s in "$@"; do dirs+=("$ROOT/$s"); done
else dirs=("$ROOT"/SRR*); fi

for dir in "${dirs[@]}"; do
  dir=${dir%/}; s=$(basename "$dir")
  seeds=$dir/$SEEDS
  complete "$seeds/run_summary.json" || { echo "$s: no complete $SEEDS, skipped"; continue; }
  graph=$(field "$seeds/run_summary.json" graph)
  [[ -n $graph ]] || { echo "$s: graph path missing in $SEEDS/run_summary.json, skipped"; continue; }
  for arm in old ml; do
    out=$dir/${LABEL}_${arm}
    complete "$out/summary.json" && continue
    [[ -e $out ]] && mv "$out" "$out.incomplete.$(date +%s)"
    if [[ $arm == old ]]; then
      method=(--coverage-method evidence --max-context-paths 256 --min-branch-support 0.998 --max-reported-contigs 0)
    else
      method=(--coverage-method ml --branch-model "$MODEL")
    fi
    echo "$(stamp) $s $arm"
    began=$(date +%s)
    "$MCAAT" phage-curate --arrays "$dir" --graph "$graph" --extension-seeds "$seeds" --output "$out" \
      --min-contig-length 500 --max-flank-length 750 --beam-width 64 --threads "$THREADS" \
      --source-array-crossing false --crispr-repeat-barrier true "${method[@]}" \
      > "$dir/${LABEL}_${arm}.log" 2>&1 \
      || { echo "$(stamp) $s $arm FAILED, see $dir/${LABEL}_${arm}.log"; continue 2; }
    echo "$(stamp) $s $arm done in $(( $(date +%s) - began )) s"
  done
done
echo "$(stamp) batch finished"
