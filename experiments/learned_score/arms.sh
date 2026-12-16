#!/usr/bin/env bash
# Experiment C: the length/gap arms (default, len3, gap4, len3gap4) of every run
# in one group, with the v0.7.0 binary and the paper config plus --ms1-polygon,
# as 79i_lowinput_relaxed_run.sh. Records MS1 points and frame-binary bytes,
# runs precursor_area, and keeps the outputs for score_filters.py (len3gap4 is
# its base) and sage.sh, which deletes them. Resumable: a scored run+arm is
# skipped.   usage: arms.sh GROUP   (through ajs)
set -euo pipefail
GROUP="$1"
H="$(cd "$(dirname "$0")" && pwd)"
BIN=/home/patrick-garrett/.cache/dnoise_bins/dnoise-0.7.0
AREA=/home/patrick-garrett/.cache/dnoise_bins/precursor_area-0.7.0
CFG=/home/patrick-garrett/Repos/d_noise-paper/paper/analysis/config/dnoise.toml
W=/home/patrick-garrett/.cache/dnoise_learned_score
SIZES=$W/sizes.tsv
mkdir -p $W
[ -f $SIZES ] || printf 'label\tarm\tms1\tbytes\tseconds\n' > $SIZES
awk -F'\t' -v g="$GROUP" 'NR>1 && $2==g {print $1"\t"$3}' "$H/runs.tsv" | while IFS=$'\t' read -r label path; do
  for arm in default len3 gap4 len3gap4; do
    if grep -q "^$label	$arm	" $SIZES; then echo "$label $arm already done"; continue; fi
    case $arm in
      default) ex=() ;; len3) ex=(--min-feature-length 3) ;; gap4) ex=(--max-internal-gap 4) ;;
      len3gap4) ex=(--min-feature-length 3 --max-internal-gap 4) ;;
    esac
    o=$W/den/$arm/$(basename "$path"); mkdir -p "$(dirname "$o")" "$W/areas/$arm"; rm -rf "$o"
    t0=$(date +%s.%N)
    "$BIN" "$path" "$o" --config "$CFG" --ms1-polygon --threads "${AJS_CPU:-8}" "${ex[@]}" > /dev/null 2>&1
    t1=$(date +%s.%N)
    "$AREA" "$path" "$o" "$W/areas/$arm/$label.csv" > /dev/null
    pts=$(python3 -c 'import sqlite3,sys; print(sqlite3.connect(f"file:{sys.argv[1]}?mode=ro", uri=True).execute("SELECT SUM(NumPeaks) FROM Frames WHERE MsMsType = 0").fetchone()[0])' "$o/analysis.tdf")
    printf '%s\t%s\t%s\t%s\t%s\n' "$label" "$arm" "$pts" "$(stat -c %s "$o/analysis.tdf_bin")" "$(echo "$t1 - $t0" | bc)" >> $SIZES
    echo "$label $arm done"
  done
done
