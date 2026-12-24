#!/usr/bin/env bash
# The three denoised arms of one run (through ajs). Resumable.   usage: denoise.sh LABEL
set -euo pipefail
H="$(cd "$(dirname "$0")" && pwd)"; W=~/.cache/dnoise_background; BIN=$W/dnoise; T=${AJS_CPU:-4}
IFS=$'\t' read -r label group path < <(awk -F'\t' -v l="$1" '$1==l' "$H/runs.tsv")
S=$W/sizes; mkdir -p $S $W/reports; d=$(basename "$path"); C=(--config "$H/auto.toml" --ms1-polygon --threads "$T")
field() { python3 -c 'import json,sys; r=json.load(open(sys.argv[1]))
for k in sys.argv[2].split("."): r=r[k]
print(r)' "$1" "$2"; }
run() { # arm L G args...
  arm=$1; L=$2; G=$3; shift 3; o=$W/den/$arm/$d; r=$W/reports/$label.$arm.json
  [ -f $S/$label.$arm.tsv ] && return; rm -rf "$o" "$r"; mkdir -p "${o%/*}"
  "$BIN" "$path" "$o" "${C[@]}" "$@" --report "$r" > /dev/null 2> "${r%.json}.log"
  L=$(field $r config.filter.min_feature_length); G=$(field $r config.filter.max_internal_gap)
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' $label $group $arm $L $G $(field $r stats.kept_ms1_points) $(stat -c %s "$o/analysis.tdf_bin") > $S/$label.$arm.tsv; }
run auto - - --auto
run auto_bg - - --auto --constant-background
[ "$(cut -f4,5 $S/$label.auto.tsv)" = "$(cut -f4,5 $S/$label.auto_bg.tsv)" ]   # auto ignores the filter
[ "$(field $W/reports/$label.auto_bg.json stats.active_gates.constant_background)" = True ]
goal=$(cut -f6 $S/$label.auto_bg.tsv); L=$(cut -f4 $S/$label.auto.tsv); G=$(cut -f5 $S/$label.auto.tsv)
if [ ! -f $S/$label.control.tsv ]; then
  while :; do
    r=$W/reports/$label.try_L$L.json; rm -f $r
    "$BIN" "$path" --dry-run --skip-validation "${C[@]}" --min-feature-length $L --max-internal-gap $G --report $r > /dev/null 2>&1
    k=$(field $r stats.kept_ms1_points); echo "$label L$L g$G keeps $k, goal $goal"
    [ "$k" -le "$goal" ] && break; L=$((L+1))
  done
  run control $L $G --min-feature-length $L --max-internal-gap $G
fi
cat $S/$label.*.tsv
