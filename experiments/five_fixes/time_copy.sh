#!/usr/bin/env bash
# Item 4 alone: the final build with and without record copying, 5 alternating
# repeats, wall and CPU seconds. ajs exclusive. Output on the root drive.
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd)
C=$HOME/.cache/dnoise_dynamic; W=$C/time; mkdir -p "$W"
R=/home/patrick-garrett/Data/dnoise/data
OUT=$H/timing_copy.tsv; printf 'run\tbinary\trep\tseconds\tuser\tsys\n' > "$OUT"
for spec in \
  dia5_A1:$R/dia_5min/raw/LFQ_Ultra2_diaPASEF_5min_50ng_Condition_A_REP1.d \
  dda5_A1:$R/dda_5min/raw/LFQ_Ultra2_PASEF_5min_50ng_Condition_A_REP1.d; do
  for rep in 1 2 3 4 5; do
    order="nocopy final"; [ $((rep % 2)) = 0 ] && order="final nocopy"
    for b in $order; do
      rm -rf "$W/o.d"
      /usr/bin/time -o "$W/t" -f '%e\t%U\t%S' "$C/bins/$b" "${spec#*:}" "$W/o.d" \
        --threads "${AJS_CPU:-20}" > /dev/null 2> "$W/log"
      printf '%s\t%s\t%s\t%s\n' "${spec%%:*}" "$b" "$rep" "$(cat "$W/t")" | tee -a "$OUT"
    done
  done
done
rm -rf "$W"
