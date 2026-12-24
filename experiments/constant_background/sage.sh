#!/usr/bin/env bash
# One Sage search per group and arm, as check C (through ajs). Deletes the arm's .d
# copies when the search is done.   usage: sage.sh GROUP ARM
set -euo pipefail
H="$(cd "$(dirname "$0")" && pwd)"; P=/home/patrick-garrett/Repos/d_noise-paper/paper/analysis; W=~/.cache/dnoise_background
SAGE=$P/tools/sage-0.15.0-beta.1/sage-v0.15.0-beta.1-x86_64-unknown-linux-gnu/sage; OUT=$W/sage/$1/$2; mkdir -p $OUT; cd $W
files=(); while IFS=$'\t' read -r l g p; do files+=("$W/den/$2/$(basename "$p")"); done < <(awk -F'\t' -v g="$1" '$2==g' "$H/runs.tsv")
if [ ! -f $OUT/lfq.tsv ]; then
  for f in "${files[@]}"; do [ -d "$f" ] || { echo "missing $f" >&2; exit 1; }; done
  export RAYON_NUM_THREADS=${AJS_CPU:-6}
  "$SAGE" $P/config/sage.json -f /home/patrick-garrett/Data/dnoise/data/fasta/hybrid.fasta -o $OUT --batch-size 2 "${files[@]}" > $OUT/log 2>&1
fi
for f in "${files[@]}"; do rm -rf "$f"; done
echo "$1 $2 sage done"
