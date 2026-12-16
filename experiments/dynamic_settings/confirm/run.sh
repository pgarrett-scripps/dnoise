#!/usr/bin/env bash
# run.sh LABEL: one run of the frozen pilot estimator (dyn.py, byte-identical to pilot/dyn.py)
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd)
read -r name d rep < <(awk -F'\t' -v n="$1" '$1==n' "$H/jobs.tsv")
export NUMBA_CACHE_DIR=$HOME/.cache/dnoise_dynamic/numba
mkdir -p "$NUMBA_CACHE_DIR" "$H/logs"
cd /home/patrick-garrett/Repos/d_noise-paper/paper/analysis   # read-only: uv env and scripts/_streak,_tdfbin
uv run --no-sync --with numba python "$H/dyn.py" "$name" "$d" "$rep" | tee "$H/logs/$name.log"
