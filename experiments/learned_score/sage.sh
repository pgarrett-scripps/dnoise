#!/usr/bin/env bash
# Experiment C: one Sage search per group and arm, all runs of the group in one
# search (FDR per arm), Sage 0.15.0-beta.1 with the paper's config/sage.json and
# hybrid.fasta (human, yeast, E. coli), as 05_search.sh. The original arm reads
# the raw runs; every other arm reads WORK/den/<arm> and deletes the group's
# .d there afterwards. Skips a finished search.
#   usage: sage.sh GROUP ARM   (through ajs)
set -euo pipefail
GROUP="$1"; ARM="$2"
H=$(cd "$(dirname "$0")" && pwd); P=/home/patrick-garrett/Repos/d_noise-paper/paper/analysis
W=/home/patrick-garrett/.cache/dnoise_learned_score
SAGE=$P/tools/sage-0.15.0-beta.1/sage-v0.15.0-beta.1-x86_64-unknown-linux-gnu/sage
OUT=$W/sage/$GROUP/$ARM; mkdir -p $OUT
files=()
while IFS=$'\t' read -r label path; do
  if [ "$ARM" = original ]; then files+=("$path"); else files+=("$W/den/$ARM/$(basename "$path")"); fi
done < <(awk -F'\t' -v g="$GROUP" 'NR>1 && $2==g {print $1"\t"$3}' "$H/runs.tsv")
if [ ! -f $OUT/lfq.tsv ]; then
  for f in "${files[@]}"; do [ -d "$f" ] || { echo "missing $f" >&2; exit 1; }; done
  export RAYON_NUM_THREADS=${AJS_CPU:-8}
  /usr/bin/time -v -o $OUT/search.time "$SAGE" $P/config/sage.json \
    -f /home/patrick-garrett/Data/dnoise/data/fasta/hybrid.fasta -o $OUT --batch-size 2 "${files[@]}" > $OUT/log 2>&1
fi
[ "$ARM" = original ] || for f in "${files[@]}"; do rm -rf "$f"; done
echo "$GROUP $ARM sage done"
