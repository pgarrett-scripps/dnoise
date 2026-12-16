#!/usr/bin/env bash
set -euo pipefail
H=$(dirname "$(readlink -f "$0")"); P=/home/patrick-garrett/Repos/d_noise-paper/paper/analysis
export PYTHONPYCACHEPREFIX=$H/pyc NUMBA_CACHE_DIR=$H/numba RAYON_NUM_THREADS=${AJS_CPU:-8} OMP_NUM_THREADS=${AJS_CPU:-8}
cd $P; uv run --with numba --with scikit-learn python $H/score_filters.py
for a in bg_len3 bg_len3gap4 self_len3 self_mid oracle_len3 oracle_mid random_len3; do
  mkdir -p $H/sage/$a
  $P/tools/sage-0.15.0-beta.1/sage-v0.15.0-beta.1-x86_64-unknown-linux-gnu/sage $P/config/sage.json -f /home/patrick-garrett/Data/dnoise/data/fasta/hybrid.fasta -o $H/sage/$a --batch-size 2 $H/den/$a/*.d > $H/sage/$a/log 2>&1
  rm -rf $H/den/$a; echo "$a sage done"
done
