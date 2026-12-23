#!/usr/bin/env bash
# Runs outside the scoring list, for the one allowed tuning round (through ajs).
set -euo pipefail
W=~/.cache/dnoise_ghost; P=~/Data/dnoise/data/platforms/raw; H="$(cd "$(dirname "$0")" && pwd)"
BIN=~/.cache/dnoise_ghost_target/release/score; export RAYON_NUM_THREADS=${AJS_CPU:-4}
while read -r l r; do
  [ -f $W/boxes/$l.csv ] || python3 -I "$H/gen_boxes.py" "$P/$r" $W/boxes/$l.csv > /dev/null
  f="$H/results/distances/$l.txt"; mkdir -p "${f%/*}"; [ -s "$f" ] || ${BIN%score}distances "$P/$r" > "$f"
  $BIN $l "$P/$r" $W/boxes/$l.csv "$f" 40
done <<'RUNS'
ultra2_hye_15min LFQ_Ultra2_PASEF_15min_50ng_Condition_A_REP1.d
ht_hela_200ng AD_MS_036_AS1_S4-G1_1_5550.d
pro2_hela_coli_1to1 250107_Hela_coli_1_1_DDA_a_Slot1-51_1_9376.d
scp_tcell_5 TCell_5C_22B_I50_L25_Slot1-37_1_2722.d
RUNS
