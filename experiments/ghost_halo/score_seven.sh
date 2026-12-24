#!/usr/bin/env bash
# Steps a and b on the seven runs of the rule, once, after the tuning round (through
# ajs). The distance lists come from the learning frames and are all written first.
set -euo pipefail
W=~/.cache/dnoise_ghost; D=~/Data/dnoise/data; P=$D/platforms/raw; H="$(cd "$(dirname "$0")" && pwd)"
O=~/Data/scratch/dnoise_halo_learned/boxes; BIN=~/.cache/dnoise_ghost_target/release; export RAYON_NUM_THREADS=${AJS_CPU:-4}
declare -A R=( [A1]=$D/dda_5min/raw/LFQ_Ultra2_PASEF_5min_50ng_Condition_A_REP1.d [A2]=$D/dda_5min/raw/LFQ_Ultra2_PASEF_5min_50ng_Condition_A_REP2.d
 [B1]=$D/dda_5min/raw/LFQ_Ultra2_PASEF_5min_50ng_Condition_B_REP1.d [ht_hela_50ng]=$P/AD_MS_036_AV1_S3-H1_1_6077.d
 [pro2_hela_y12]="$P/210903_EV1106_30SPD_DDA_HeLa+Yeast_50ng+12p5ng_1_S1-B1_1_581.d" [scp_hela_10ng]=$P/HeLa_Con1_10ng_R2_I50_L25_Slot1-52_1_3171.d
 [scp_tcell_40]=$P/TCell_40C_23H_I50_L25_Slot1-41_1_2726.d )
L="A1 A2 B1 ht_hela_50ng pro2_hela_y12 scp_hela_10ng scp_tcell_40"
for l in $L; do f=$H/results/distances/$l.txt; [ -s $f ] || $BIN/distances "${R[$l]}" > $f; echo "$l: $(cat $f)"; done
for l in $L; do b=$O/$l.csv; [ -f $b ] || { b=$W/boxes/$l.csv; [ -f $b ] || python3 -I $H/gen_boxes.py "${R[$l]}" $b > /dev/null; }
  $BIN/score $l "${R[$l]}" $b $H/results/distances/$l.txt 40 | tee $H/results/seven_$l.txt; done
