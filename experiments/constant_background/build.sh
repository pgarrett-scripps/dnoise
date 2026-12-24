#!/usr/bin/env bash
set -euo pipefail
W=~/.cache/dnoise_background; mkdir -p $W; export CARGO_TARGET_DIR=$W/target; cd ~/Repos/dnoise-optional
[ "$(git rev-parse --short HEAD)" = c4491e6 ] && [ -z "$(git status --porcelain)" ]
cargo build --release --bin dnoise -j ${AJS_CPU:-4} 2>&1 | tail -1; cp $W/target/release/dnoise $W/dnoise; rm -rf $W/target
