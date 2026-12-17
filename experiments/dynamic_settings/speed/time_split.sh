#!/usr/bin/env bash
# Split --auto's added time: default vs the auto-chosen setting given explicitly
# (setting effect) vs --auto (setting effect + estimator). 3 reps, ajs exclusive.
set -euo pipefail
H="$(cd "$(dirname "$0")" && pwd)"
BIN=$HOME/.cache/dnoise_dynamic_target/release/dnoise
W=$HOME/.cache/dnoise_dynamic/d; mkdir -p "$W"
T=${AJS_CPU:-20}
OUT="${OUT:-$H/timing_split.tsv}"; printf 'run\tarm\trep\tseconds\n' > "$OUT"
for spec in \
  "dia5_A1:/home/patrick-garrett/Data/dnoise/data/dia_5min/raw/LFQ_Ultra2_diaPASEF_5min_50ng_Condition_A_REP1.d:4:2" \
  "dda5_A1:/home/patrick-garrett/Data/dnoise/data/dda_5min/raw/LFQ_Ultra2_PASEF_5min_50ng_Condition_A_REP1.d:3:4"; do
  IFS=: read -r name in L G <<< "$spec"
  for rep in 1 2 3; do
    for arm in default chosen auto; do
      o=$W/$name.d; rm -rf "$o"
      case $arm in default) ex=();; chosen) ex=(--min-feature-length "$L" --max-internal-gap "$G");; auto) ex=(--auto);; esac
      t0=$(date +%s.%N)
      "$BIN" "$in" "$o" --threads "$T" "${ex[@]}" > /dev/null 2> "$W/$name.$arm.log"
      t1=$(date +%s.%N)
      printf '%s\t%s\t%s\t%s\n' "$name" "$arm" "$rep" "$(echo "$t1 - $t0" | bc)" | tee -a "$OUT"
    done
  done
done
rm -rf "$W"
