#!/usr/bin/env bash
# Experiment C: learned point score arms (self_len3, self_mid, random_len3) for
# one group, after arms.sh. Same environment as the lead's run.sh; the paper
# repo is only read (bytecode and numba caches go to the cache dir).
#   usage: score.sh GROUP   (through ajs)
set -euo pipefail
H=$(cd "$(dirname "$0")" && pwd); P=/home/patrick-garrett/Repos/d_noise-paper/paper/analysis
W=/home/patrick-garrett/.cache/dnoise_learned_score; mkdir -p $W
export PYTHONPYCACHEPREFIX=$W/pyc NUMBA_CACHE_DIR=$W/numba RAYON_NUM_THREADS=${AJS_CPU:-8} OMP_NUM_THREADS=${AJS_CPU:-8}
cd $P; uv run --no-sync --with numba --with scikit-learn python $H/score_c.py "$@"
