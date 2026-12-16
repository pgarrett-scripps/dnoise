#!/usr/bin/env bash
# Experiment B, whole-run scoring of one run (through ajs). Paper config plus
# --ms1-polygon; only the halo stage changes between arms:
#   pf_<F>  box halo at peak_fraction F (F = 0 removes nothing)
#   v3a     A1's learned profile, no isotope protection
#   v3b     A1's learned profile, isotope protection
#   v3c     profile learned on this run, isotope protection (box below the
#           parent floor, recorded in provenance)
# Each output gets precursor_area (raw vs denoised MS1 area per instrument-picked
# precursor), its MS1 points and frame-binary bytes are recorded, and it is
# deleted. Arms already scored are skipped, so a rerun only does what is new.
#   usage: run_whole.sh LABEL [ARM...]
set -euo pipefail
LABEL="$1"; shift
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
IN="${RUN[$LABEL]}"
BIN=/home/patrick-garrett/.cache/dnoise_halo_target/release/dnoise
AREA=/home/patrick-garrett/.cache/dnoise_bins/precursor_area-0.7.0
CFG=/home/patrick-garrett/Repos/d_noise-paper/paper/analysis/config/dnoise.toml
W=/home/patrick-garrett/Data/scratch/dnoise_halo_learned
PROFILE=$W/scores/A1.profile.json
OUT=$W/whole/$LABEL
mkdir -p "$OUT/areas" "$OUT/tmp"
SIZES="$OUT/sizes.tsv"
[ -f "$SIZES" ] || printf 'arm\tms1_points\tbinary_bytes\tseconds\n' > "$SIZES"
ARMS=("$@")
[ ${#ARMS[@]} -gt 0 ] || ARMS=(pf_0 pf_0.01 pf_0.02 pf_0.04 pf_0.06 pf_0.08 pf_0.10 pf_0.12 pf_0.15 pf_0.20 pf_0.30 pf_0.40 pf_0.50 v3a v3b v3c)
for arm in "${ARMS[@]}"; do
  if grep -q "^$arm	" "$SIZES"; then echo "$arm already scored"; continue; fi
  case "$arm" in
    pf_*) extra=(--halo-peak-fraction "${arm#pf_}") ;;
    v3a)  extra=(--halo-profile "$PROFILE" --no-halo-learned-iso) ;;
    v3b)  extra=(--halo-profile "$PROFILE") ;;
    v3c)  extra=(--halo-learned) ;;
    *) echo "unknown arm $arm" >&2; exit 1 ;;
  esac
  d="$OUT/tmp/out.d"; rm -rf "$d"
  t0=$(date +%s.%N)
  RUST_LOG=dnoise=info "$BIN" "$IN" "$d" --config "$CFG" --ms1-polygon \
    --threads "${AJS_CPU:-8}" "${extra[@]}" 2> "$OUT/$arm.log"
  t1=$(date +%s.%N)
  "$AREA" "$IN" "$d" "$OUT/areas/$arm.csv"
  pts=$(python3 -c 'import sqlite3,sys; print(sqlite3.connect(f"file:{sys.argv[1]}?mode=ro", uri=True).execute("SELECT SUM(NumPeaks) FROM Frames WHERE MsMsType = 0").fetchone()[0])' "$d/analysis.tdf")
  [ "$arm" = v3c ] && cp "$d/dnoise.provenance.json" "$OUT/v3c.provenance.json"
  printf '%s\t%s\t%s\t%s\n' "$arm" "$pts" "$(stat -c %s "$d/analysis.tdf_bin")" "$(echo "$t1 - $t0" | bc)" >> "$SIZES"
  rm -rf "$d"
  echo "$LABEL $arm done"
done
grep -h "learned halo" "$OUT"/v3*.log || true
