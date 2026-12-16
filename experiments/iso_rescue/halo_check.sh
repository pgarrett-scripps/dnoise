#!/usr/bin/env bash
# Experiment A: share of rescued points the halo stage keeps, vs the share of
# default survivors it keeps, on every 20th MS1 frame of the six SCP runs and
# the five controls.   (through ajs, after a build with the example)
set -euo pipefail
cd /home/patrick-garrett/Repos/dnoise-iso-rescue
export CARGO_TARGET_DIR=/home/patrick-garrett/.cache/dnoise_iso_target
cargo build --release -j "${AJS_CPU:-8}" --example iso_rescue_halo
BIN=$CARGO_TARGET_DIR/release/examples/iso_rescue_halo
CFG=/home/patrick-garrett/Repos/d_noise-paper/paper/analysis/config/dnoise.toml
RAW=/home/patrick-garrett/Data/dnoise/data/platforms/raw
OUT=/home/patrick-garrett/Data/scratch/dnoise_iso_rescue/results/halo_check.tsv
mkdir -p "$(dirname "$OUT")"; : > "$OUT"
for r in TCell_1C_20A_I50_L25_Slot1-48_1_2740.d TCell_5C_22B_I50_L25_Slot1-37_1_2722.d \
         TCell_40C_23H_I50_L25_Slot1-41_1_2726.d HeLa_Con1_10ng_R2_I50_L25_Slot1-52_1_3171.d \
         HeLa_Con4_1ng_R2_I50_L25_Slot1-49_1_3167.d HeLa_Con7_156pg_R2_I50_L25_Slot1-46_1_3164.d \
         LFQ_Ultra_PASEF_5min_250pg_Condition_A_REP1.d LFQ_Ultra_PASEF_15min_250pg_Condition_A_REP1.d \
         AD_MS_036_AV1_S3-H1_1_6077.d CAD20211212chenc_WOSP00101_DDA_60min_A549_rep1_1_Slot1-10_1_3152.d \
         250107_Hela_coli_1_1_DDA_a_Slot1-51_1_9376.d; do
  RAYON_NUM_THREADS="${AJS_CPU:-8}" "$BIN" "$RAW/$r" "$CFG" 20 | tee -a "$OUT"
done
