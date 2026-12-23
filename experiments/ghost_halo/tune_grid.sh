#!/usr/bin/env bash
# The one allowed tuning round (through ajs). Runs outside the scoring list, default
# streak setting. Resumable. Choice rule, fixed before the first look: among variants
# that lose no more signal than the box on every run, the lowest mean of ghosts left
# relative to the box; within 5% of it, the shortest ghost list.
set -euo pipefail
W=~/.cache/dnoise_ghost; P=~/Data/dnoise/data/platforms/raw; H="$(cd "$(dirname "$0")" && pwd)"
BIN=~/.cache/dnoise_ghost_target/release/score; export RAYON_NUM_THREADS=${AJS_CPU:-4}; T=$H/results/tune_grid.tsv
for v in reach=60 reach=60,iso=1 reach=60,iso=1,centre=6 reach=60,iso=1,centre=1000 reach=60,iso=1,past=0 reach=60,iso=1,past=0,centre=1000 \
  reach=60,iso=1,past=0,centre=1000,ratio=1.5 reach=60,iso=1,ratio=1.5 reach=60,iso=1,share=0.99 reach=60,iso=1,past=0,centre=1000,share=0.99 \
  reach=60,iso=1,yield=0.15 reach=60,iso=1,yield=0.15,apart=5 reach=60,iso=1,past=0,centre=1000,yield=0.15,apart=5 reach=60,iso=1,past=0,centre=1000,yield=0.3,apart=5; do
while read -r l r; do
  grep -qP "^ROW\t$l\tdefault\t$v\t" $T 2>/dev/null && continue
  TUNE=$v $BIN $l "$P/$r" $W/boxes/$l.csv "$H/results/distances/$l.txt" 40 | grep ^ROW >> $T
done <<'RUNS'
ultra2_hye_15min LFQ_Ultra2_PASEF_15min_50ng_Condition_A_REP1.d
ht_hela_200ng AD_MS_036_AS1_S4-G1_1_5550.d
pro2_hela_coli_1to1 250107_Hela_coli_1_1_DDA_a_Slot1-51_1_9376.d
scp_tcell_5 TCell_5C_22B_I50_L25_Slot1-37_1_2722.d
RUNS
done
