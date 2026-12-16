#!/usr/bin/env bash
# Experiment A runtime: default vs --iso-rescue, 3 repeats each, alternating,
# on two SCP runs and one bulk run, paper config. Submit with exclusive=true.
set -euo pipefail
PAPER=/home/patrick-garrett/Repos/d_noise-paper/paper/analysis
BIN=/home/patrick-garrett/.cache/dnoise_iso_target/release/dnoise
RAW=/home/patrick-garrett/Data/dnoise/data/platforms/raw
WORK=/home/patrick-garrett/Data/scratch/dnoise_iso_rescue/timing
OUT=/home/patrick-garrett/Data/scratch/dnoise_iso_rescue/results/timing.tsv
mkdir -p "$WORK"; printf 'run\tarm\trep\tseconds\n' > "$OUT"
for r in TCell_40C_23H_I50_L25_Slot1-41_1_2726.d HeLa_Con1_10ng_R2_I50_L25_Slot1-52_1_3171.d \
         250107_Hela_coli_1_1_DDA_a_Slot1-51_1_9376.d; do
  for rep in 1 2 3; do
    for arm in default rescue; do
      extra=(); [ $arm = rescue ] && extra=(--iso-rescue)
      rm -rf "${WORK:?}/out.d"
      t0=$(date +%s.%N)
      "$BIN" "$RAW/$r" "$WORK/out.d" --config "$PAPER/config/dnoise.toml" --ms1-polygon \
        --threads "${AJS_CPU:-8}" "${extra[@]}" >/dev/null 2>&1
      t1=$(date +%s.%N)
      printf '%s\t%s\t%s\t%s\n' "$r" "$arm" "$rep" "$(echo "$t1 - $t0" | bc)" >> "$OUT"
    done
  done
done
rm -rf "${WORK:?}"
cat "$OUT"
