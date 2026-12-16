#!/usr/bin/env bash
# Experiment B: build halo_v3 and score one run (through ajs).
#   usage: run_one.sh LABEL [extra halo_v3 args...]
set -euo pipefail
LABEL="$1"; shift
cd /home/patrick-garrett/Repos/dnoise-halo-learned
export CARGO_TARGET_DIR=/home/patrick-garrett/.cache/dnoise_halo_target
D=/home/patrick-garrett/Data/dnoise/data
declare -A RUN=(
  [A1]=$D/dda_5min/raw/LFQ_Ultra2_PASEF_5min_50ng_Condition_A_REP1.d
  [A2]=$D/dda_5min/raw/LFQ_Ultra2_PASEF_5min_50ng_Condition_A_REP2.d
  [B1]=$D/dda_5min/raw/LFQ_Ultra2_PASEF_5min_50ng_Condition_B_REP1.d
  [pro2_hela_y12]="$D/platforms/raw/210903_EV1106_30SPD_DDA_HeLa+Yeast_50ng+12p5ng_1_S1-B1_1_581.d"
  [pro_a549]=$D/platforms/raw/CAD20211212chenc_WOSP00101_DDA_60min_A549_rep1_1_Slot1-10_1_3152.d
  [ht_hela_50ng]=$D/platforms/raw/AD_MS_036_AV1_S3-H1_1_6077.d
  [scp_hela_10ng]=$D/platforms/raw/HeLa_Con1_10ng_R2_I50_L25_Slot1-52_1_3171.d
)
W=/home/patrick-garrett/Data/scratch/dnoise_halo_learned
mkdir -p $W/scores
EXTRA=(--kernel-from "${RUN[A1]}")
[ "$LABEL" = A1 ] && EXTRA+=(--replicate "${RUN[A2]}" --replicate "${RUN[B1]}")
RAYON_NUM_THREADS="${AJS_CPU:-8}" $CARGO_TARGET_DIR/release/examples/halo_v3 \
  --run "${RUN[$LABEL]}" --label "$LABEL" \
  --config /home/patrick-garrett/Repos/d_noise-paper/paper/analysis/config/dnoise.toml \
  --boxes "$W/boxes/$LABEL.csv" --out "$W/scores/$LABEL.csv" "${EXTRA[@]}" "$@"
cat "$W/scores/$LABEL.csv"
