#!/bin/bash
# Gate and release build of the try/iso-rescue branch (through ajs).
set -euo pipefail
cd /home/patrick-garrett/Repos/dnoise-iso-rescue
export CARGO_TARGET_DIR=/home/patrick-garrett/.cache/dnoise_iso_target
J=${AJS_CPU:-8}
cargo fmt --all --check
cargo clippy --workspace --all-targets -j $J -- -D warnings
cargo test --workspace -j $J -- --test-threads=$J 2>&1 | tee $CARGO_TARGET_DIR/test.log
grep -E "^test result" $CARGO_TARGET_DIR/test.log | awk '{p+=$4; f+=$6} END {print "TOTAL passed="p" failed="f}'
cargo build --release -j $J --bin dnoise --example precursor_area
echo BUILD_OK
