#!/usr/bin/env bash
# New binary against v0.7.0 outputs in $REF: the points of every frame, every
# analysis.tdf column but Frames.TimsId, and the provenance.
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd)
C=$HOME/.cache/dnoise_dynamic; REF=$C/ref; NEW=$C/bins/${1:-final}; W=$C/new
R=/home/patrick-garrett/Data/dnoise/data
DIA=$R/dia_5min/raw/LFQ_Ultra2_diaPASEF_5min_50ng_Condition_A_REP1.d
DDA=$R/dda_5min/raw/LFQ_Ultra2_PASEF_5min_50ng_Condition_A_REP1.d
LOW=$R/platforms/raw/HeLa_Con7_156pg_R2_I50_L25_Slot1-46_1_3164.d
mkdir -p "$W"; fail=0
check() {
  local n=$1 in=$2; shift 2
  "$NEW" "$in" "$W/$n.d" --threads "${AJS_CPU:-8}" "$@" > /dev/null 2> "$W/$n.log"
  python3 "$H/compare.py" "$REF/$n.d" "$W/$n.d" || fail=1
  a=$("$C/bins/frame_digest" "$REF/$n.d" | cut -f2-); b=$("$C/bins/frame_digest" "$W/$n.d" | cut -f2-)
  [ "$a" = "$b" ] && echo "$n points IDENTICAL $b" || { echo "$n points DIFFERENT: $a / $b"; fail=1; }
  rm -rf "$W/$n.d"
}
check dia "$DIA"; check dda "$DDA"; check low "$LOW"
check dda_msms "$DDA" --denoise-msms; check dia_msms "$DIA" --denoise-msms
[ $fail = 0 ] && echo ALL_IDENTICAL
exit $fail
