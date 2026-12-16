#!/usr/bin/env bash
# Experiment A: Sage search of the six SCP outputs of one arm, all six in one
# search so FDR is per arm, with the paper's Sage build, config and FASTA
# (79j_lowinput_search.sh). Deletes the arm's denoised .d afterwards.
#   usage: sage_arm.sh <arm>   (through ajs, after run_arm.sh <arm>)
set -euo pipefail
ARM="$1"
PAPER=/home/patrick-garrett/Repos/d_noise-paper/paper/analysis
SAGE_BIN="$PAPER/tools/sage-0.15.0-beta.1/sage-v0.15.0-beta.1-x86_64-unknown-linux-gnu/sage"
FASTA=/home/patrick-garrett/Data/dnoise/data/fasta/hybrid.fasta
WORK=/home/patrick-garrett/Data/scratch/dnoise_iso_rescue
SRC="$WORK/denoised/$ARM"
OUT="$WORK/results/$ARM/sage"
SCP=(TCell_1C_20A_I50_L25_Slot1-48_1_2740.d TCell_5C_22B_I50_L25_Slot1-37_1_2722.d
     TCell_40C_23H_I50_L25_Slot1-41_1_2726.d HeLa_Con1_10ng_R2_I50_L25_Slot1-52_1_3171.d
     HeLa_Con4_1ng_R2_I50_L25_Slot1-49_1_3167.d HeLa_Con7_156pg_R2_I50_L25_Slot1-46_1_3164.d)
mkdir -p "$OUT"
files=()
for r in "${SCP[@]}"; do
  [ -d "$SRC/$r" ] || { echo "missing $SRC/$r" >&2; exit 1; }
  files+=("$SRC/$r")
done
export RAYON_NUM_THREADS="${AJS_CPU:-8}"
/usr/bin/time -v -o "$OUT/search.time" \
  "$SAGE_BIN" "$PAPER/config/sage.json" -f "$FASTA" -o "$OUT" --batch-size 2 "${files[@]}"
rm -rf "${SRC:?}"
echo "$ARM sage done"
