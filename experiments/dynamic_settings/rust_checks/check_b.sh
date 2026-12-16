#!/usr/bin/env bash
# Check B for one run: Rust even-frame estimates and Python true_mean on the same frames.
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd)
BIN=${BIN:-$HOME/.cache/dnoise_dynamic_target/release/examples/auto_estimate}
read -r n d r < <(awk -F'\t' -v n="$1" '$1==n' "$H/runs.tsv")
RAYON_NUM_THREADS=${AJS_CPU:-1} "$BIN" "$d" > "$H/b/rust_$n.csv" 2> "$H/b/rust_$n.log"
export NUMBA_CACHE_DIR=$HOME/.cache/dnoise_dynamic/numba
cd /home/patrick-garrett/Repos/d_noise-paper/paper/analysis   # read-only: uv env and scripts/_streak,_tdfbin
uv run --no-sync --with numba python "$H/b/dyn_even.py" "$n" "$d" "$r" | tee "$H/b/$n.log"
