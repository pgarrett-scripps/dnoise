#!/usr/bin/env bash
# Check C: one Sage search of the auto arm per group (all runs of the group in
# one search, as the cached arms), Sage 0.15.0-beta.1, paper sage.json and
# hybrid.fasta. Deletes the group's denoised .d afterwards.
#   usage: sage.sh GROUP   (through ajs)
set -euo pipefail
GROUP="$1"
H=$(cd "$(dirname "$0")" && pwd); P=/home/patrick-garrett/Repos/d_noise-paper/paper/analysis
W=$HOME/.cache/dnoise_dynamic/c
SAGE=$P/tools/sage-0.15.0-beta.1/sage-v0.15.0-beta.1-x86_64-unknown-linux-gnu/sage
OUT=$W/sage/$GROUP/auto; mkdir -p "$OUT"
files=()
while IFS=$'\t' read -r label path; do files+=("$W/den/$GROUP/$(basename "$path")"); done < <(awk -F'\t' -v g="$GROUP" 'NR>1 && $2==g {print $1"\t"$3}' "$H/runs.tsv")
if [ ! -f "$OUT/lfq.tsv" ]; then
  for f in "${files[@]}"; do [ -d "$f" ] || { echo "missing $f" >&2; exit 1; }; done
  export RAYON_NUM_THREADS=${AJS_CPU:-8}
  /usr/bin/time -v -o "$OUT/search.time" "$SAGE" $P/config/sage.json \
    -f /home/patrick-garrett/Data/dnoise/data/fasta/hybrid.fasta -o "$OUT" --batch-size 2 "${files[@]}" > "$OUT/log" 2>&1
fi
for f in "${files[@]}"; do rm -rf "$f"; done
echo "$GROUP auto sage done"
