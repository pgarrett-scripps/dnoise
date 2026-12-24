#!/usr/bin/env bash
# Tallies of all files with the chosen window (through ajs).   usage: tally.sh SCANS TOFS
set -euo pipefail; export RAYON_NUM_THREADS=${AJS_CPU:-4}
E="$(cd "$(dirname "$0")" && pwd)"; W=~/.cache/dnoise_density; : > "$E/results/cost.txt"
while IFS=$'\t' read -r l p; do
  $W/local_density tally "$p" "$1" "$2" > "$E/results/tally_$l.tsv" 2> $W/err; echo "$l $(tail -1 $W/err)" | tee -a "$E/results/cost.txt"
done < "$E/runs.tsv"
