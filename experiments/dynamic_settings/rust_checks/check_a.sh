#!/usr/bin/env bash
# Check A: Rust estimates on the frames dyn.py used, one CSV per run.
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd)
BIN=${BIN:-$HOME/.cache/dnoise_dynamic_target/release/examples/auto_estimate}
mkdir -p "$H/a"
while IFS=$'\t' read -r n d r; do
  pos=$(awk -F'\t' -v n="$n" '$1==n{print $2}' "$H/sel.tsv")
  RAYON_NUM_THREADS=${AJS_CPU:-4} "$BIN" "$d" "$pos" > "$H/a/$n.csv" 2> "$H/a/$n.log"
  echo "$n $(cat "$H/a/$n.log")"
done < "$H/runs.tsv"
