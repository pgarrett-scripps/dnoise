#!/usr/bin/env bash
# Build, then raw-point counts per candidate window. Reads no signal. (through ajs)
set -euo pipefail; export PATH=$HOME/.cargo/bin:$PATH RAYON_NUM_THREADS=${AJS_CPU:-4}
E="$(cd "$(dirname "$0")" && pwd)"; W=~/.cache/dnoise_density; mkdir -p $W/out "$E/results"
cd "$E/../.."; CARGO_TARGET_DIR=$W/target cargo build --release --example local_density -j 4 2>&1 | tail -1
cp $W/target/release/examples/local_density $W/; rm -rf $W/target
while IFS=$'\t' read -r l p; do $W/local_density counts "$p" | sed "s/^/$l\t/"; done < "$E/runs.tsv" > "$E/results/counts.tsv"
cat "$E/results/counts.tsv"
