#!/usr/bin/env bash
# Old (2e2d8cf) vs new auto_estimate on the 30 counted runs: check A frames and even frames.
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd); R=$H/../rust_checks
OLD=$HOME/.cache/dnoise_dynamic/auto_estimate_2e2d8cf
NEW=${NEW:-$HOME/.cache/dnoise_dynamic/auto_estimate_new}
O=$H/identity; mkdir -p "$O"
export RAYON_NUM_THREADS=${AJS_CPU:-8}
while IFS=$'\t' read -r n d r; do
  pos=$(awk -F'\t' -v n="$n" '$1==n{print $2}' "$R/sel.tsv")
  for b in old new; do
    bin=$OLD; [ $b = new ] && bin=$NEW
    "$bin" "$d" "$pos" > "$O/${n}_a_$b.csv" 2>/dev/null
    "$bin" "$d" > "$O/${n}_even_$b.csv" 2>/dev/null
  done
  for m in a even; do
    if cmp -s "$O/${n}_${m}_old.csv" "$O/${n}_${m}_new.csv"; then s=SAME; else s=DIFF; fi
    echo -e "$n\t$m\t$s"
  done
done < "$R/runs.tsv" | tee "$O/summary.tsv"
echo "DIFF count: $(grep -c DIFF "$O/summary.tsv" || true)"
