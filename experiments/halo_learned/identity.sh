#!/usr/bin/env bash
# With --iso-rescue off, this branch must write what v0.7.0 writes. Denoise a
# ddaPASEF and a diaPASEF run with both binaries under the paper's config and
# compare the frame binary byte for byte, every analysis.tdf table row for row,
# and the provenance with its timing and host fields removed.   (through ajs)
set -euo pipefail
PAPER=/home/patrick-garrett/Repos/d_noise-paper/paper/analysis
OLD=/home/patrick-garrett/.cache/dnoise_bins/dnoise-0.7.0
NEW=/home/patrick-garrett/.cache/dnoise_halo_target/release/dnoise
WORK=/home/patrick-garrett/Data/scratch/dnoise_halo_learned/identity
HERE="$(cd "$(dirname "$0")" && pwd)"
RUNS=(/home/patrick-garrett/Data/dnoise/data/platforms/raw/HeLa_Con7_156pg_R2_I50_L25_Slot1-46_1_3164.d
      /home/patrick-garrett/Data/dnoise/data/dia_5min/raw/LFQ_Ultra2_diaPASEF_5min_50ng_Condition_A_REP1.d)
rm -rf "$WORK"; mkdir -p "$WORK/old" "$WORK/new"
for r in "${RUNS[@]}"; do
  b=$(basename "$r")
  for v in old new; do
    bin=$OLD; [ $v = new ] && bin=$NEW
    "$bin" "$r" "$WORK/$v/$b" --config "$PAPER/config/dnoise.toml" --ms1-polygon ${AJS_CPU:+--threads "$AJS_CPU"}
  done
  python3 "$HERE/compare_d.py" "$WORK/old/$b" "$WORK/new/$b"
done
rm -rf "$WORK"
echo IDENTITY_OK
