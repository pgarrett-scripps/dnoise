#!/usr/bin/env bash
# Experiment A (isotope rescue): denoise one arm over the six SCP runs and the
# five precursor_area controls, integrate every instrument-picked precursor's
# MS1 area raw vs denoised, and record MS1 points and frame-binary bytes.
# Same pipeline as the paper's 79i_lowinput_relaxed_run.sh (config/dnoise.toml
# plus --ms1-polygon), on this branch's build. Control outputs are deleted as
# soon as they are scored; SCP outputs stay for sage_arm.sh, which deletes them.
#   usage: run_arm.sh <default|len3|gap4|len3gap4|rescue>   (through ajs)
set -euo pipefail
ARM="$1"
PAPER=/home/patrick-garrett/Repos/d_noise-paper/paper/analysis
DNOISE=/home/patrick-garrett/.cache/dnoise_iso_target/release/dnoise
AREA_TOOL=/home/patrick-garrett/.cache/dnoise_bins/precursor_area-0.7.0
RAW=/home/patrick-garrett/Data/dnoise/data/platforms/raw
WORK=/home/patrick-garrett/Data/scratch/dnoise_iso_rescue
OUT="$WORK/denoised/$ARM"
RES="$WORK/results/$ARM"
case "$ARM" in
  default)  EXTRA=() ;;
  len3)     EXTRA=(--min-feature-length 3) ;;
  gap4)     EXTRA=(--max-internal-gap 4) ;;
  len3gap4) EXTRA=(--min-feature-length 3 --max-internal-gap 4) ;;
  rescue)   EXTRA=(--iso-rescue) ;;
  *) echo "unknown arm $ARM" >&2; exit 1 ;;
esac
SCP=(TCell_1C_20A_I50_L25_Slot1-48_1_2740.d TCell_5C_22B_I50_L25_Slot1-37_1_2722.d
     TCell_40C_23H_I50_L25_Slot1-41_1_2726.d HeLa_Con1_10ng_R2_I50_L25_Slot1-52_1_3171.d
     HeLa_Con4_1ng_R2_I50_L25_Slot1-49_1_3167.d HeLa_Con7_156pg_R2_I50_L25_Slot1-46_1_3164.d)
CONTROLS=(LFQ_Ultra_PASEF_5min_250pg_Condition_A_REP1.d LFQ_Ultra_PASEF_15min_250pg_Condition_A_REP1.d
          AD_MS_036_AV1_S3-H1_1_6077.d
          CAD20211212chenc_WOSP00101_DDA_60min_A549_rep1_1_Slot1-10_1_3152.d
          250107_Hela_coli_1_1_DDA_a_Slot1-51_1_9376.d)
mkdir -p "$OUT" "$RES/areas"
SIZES="$RES/sizes.tsv"
printf 'run\tms1_points\tbinary_bytes\tseconds\n' > "$SIZES"
score() {  # run, keep?
  local r="$1" keep="$2" t0 t1
  rm -rf "${OUT:?}/$r"
  t0=$(date +%s.%N)
  "$DNOISE" "$RAW/$r" "$OUT/$r" --config "$PAPER/config/dnoise.toml" --ms1-polygon \
    ${AJS_CPU:+--threads "$AJS_CPU"} "${EXTRA[@]}"
  t1=$(date +%s.%N)
  "$AREA_TOOL" "$RAW/$r" "$OUT/$r" "$RES/areas/${r%.d}.csv"
  pts=$(python3 -c 'import sqlite3,sys; print(sqlite3.connect(f"file:{sys.argv[1]}?mode=ro", uri=True).execute("SELECT SUM(NumPeaks) FROM Frames WHERE MsMsType = 0").fetchone()[0])' "$OUT/$r/analysis.tdf")
  bytes=$(stat -c %s "$OUT/$r/analysis.tdf_bin")
  printf '%s\t%s\t%s\t%s\n' "$r" "$pts" "$bytes" "$(echo "$t1 - $t0" | bc)" >> "$SIZES"
  [ "$keep" = keep ] || rm -rf "${OUT:?}/$r"
  echo "$ARM $r done"
}
for r in "${SCP[@]}"; do score "$r" keep; done
for r in "${CONTROLS[@]}"; do score "$r" drop; done
