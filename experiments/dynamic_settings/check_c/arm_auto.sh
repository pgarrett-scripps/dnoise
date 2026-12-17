#!/usr/bin/env bash
# Check C: the auto arm of one group with the branch build, the paper config
# minus its explicit length/gap (auto.toml) plus --ms1-polygon, as the cached
# line arms. ultra, ht, scp: --auto per run. dda5: one batch, one setting.
# Records frame-binary bytes, MS1 points, seconds and the chosen setting.
#   usage: arm_auto.sh GROUP   (through ajs)
set -euo pipefail
GROUP="$1"
H="$(cd "$(dirname "$0")" && pwd)"
BIN=$HOME/.cache/dnoise_dynamic_target/release/dnoise
W=$HOME/.cache/dnoise_dynamic/c
SIZES=$W/sizes.tsv
T=${AJS_CPU:-8}
mkdir -p "$W/den/$GROUP" "$W/reports"
[ -f "$SIZES" ] || printf 'label\tgroup\tms1\tbytes\tseconds\tL\tgap\tmet_limit\n' > "$SIZES"
rec() {  # label out L gap met seconds
  pts=$(python3 -c 'import sqlite3,sys; print(sqlite3.connect(f"file:{sys.argv[1]}?mode=ro", uri=True).execute("SELECT SUM(NumPeaks) FROM Frames WHERE MsMsType = 0").fetchone()[0])' "$2/analysis.tdf")
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$1" "$GROUP" "$pts" "$(stat -c %s "$2/analysis.tdf_bin")" "$6" "$3" "$4" "$5" >> "$SIZES"
}
runs=$(awk -F'\t' -v g="$GROUP" 'NR>1 && $2==g {print $1"\t"$3}' "$H/runs.tsv")
if [ "$GROUP" = dda5 ]; then
  M=$W/reports/dda5_manifest.json
  python3 "$H/gen_manifest.py" "$H/auto.toml" "$M" "$W/den/dda5" "$T" <<< "$runs"
  t0=$(date +%s.%N)
  "$BIN" batch "$M" --force --report "$W/reports/dda5.json" > /dev/null 2> "$W/reports/dda5.log"
  t1=$(date +%s.%N)
  read -r L G MET < <(python3 -c 'import json,sys; c=json.load(open(sys.argv[1]))["auto"]["choice"]; print(c["min_feature_length"], c["max_internal_gap"], c["met_limit"])' "$W/reports/dda5.json")
  while IFS=$'\t' read -r label path; do rec "$label" "$W/den/dda5/$(basename "$path")" "$L" "$G" "$MET" "$(echo "($t1 - $t0)/6" | bc -l)"; done <<< "$runs"
else
  while IFS=$'\t' read -r label path; do
    o=$W/den/$GROUP/$(basename "$path"); rm -rf "$o"; rm -f "$W/reports/$label.json"
    t0=$(date +%s.%N)
    "$BIN" "$path" "$o" --config "$H/auto.toml" --ms1-polygon --auto --threads "$T" --report "$W/reports/$label.json" > /dev/null 2> "$W/reports/$label.log"
    t1=$(date +%s.%N)
    read -r L G MET < <(python3 -c 'import json,sys; c=json.load(open(sys.argv[1]))["auto"]["choice"]; print(c["min_feature_length"], c["max_internal_gap"], c["met_limit"])' "$W/reports/$label.json")
    rec "$label" "$o" "$L" "$G" "$MET" "$(echo "$t1 - $t0" | bc)"
    echo "$label L$L g$G"
  done <<< "$runs"
fi
