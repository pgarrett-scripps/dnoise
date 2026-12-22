#!/usr/bin/env bash
# Wall time at default settings, one binary per commit, 3 alternating repeats.
# ajs exclusive. Output on the root drive.
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd)
C=$HOME/.cache/dnoise_dynamic; W=$C/time; mkdir -p "$W"
R=/home/patrick-garrett/Data/dnoise/data
OUT=$H/timing.tsv; printf 'run\tbinary\trep\tseconds\n' > "$OUT"
for spec in \
  dia5_A1:$R/dia_5min/raw/LFQ_Ultra2_diaPASEF_5min_50ng_Condition_A_REP1.d \
  dda5_A1:$R/dda_5min/raw/LFQ_Ultra2_PASEF_5min_50ng_Condition_A_REP1.d; do
  for rep in 1 2 3; do
    for b in v0.7.0 d37d129 4a661a5 final; do
      rm -rf "$W/o.d"
      t0=$(date +%s.%N)
      "$C/bins/$b" "${spec#*:}" "$W/o.d" --threads "${AJS_CPU:-20}" > /dev/null 2> "$W/log"
      t1=$(date +%s.%N)
      printf '%s\t%s\t%s\t%.2f\n' "${spec%%:*}" "$b" "$rep" "$(echo "$t1 - $t0" | bc)" | tee -a "$OUT"
    done
  done
done
rm -rf "$W"
