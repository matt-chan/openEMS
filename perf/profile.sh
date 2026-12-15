#!/bin/bash
# Metal System Trace (+ GPU counters) of one openEMS run, for where the GPU time goes.
#   perf/profile.sh <build> <case.xml> [seconds=6] [env VAR=VAL ...]
# Writes perf/profiles/<build>-<case>.trace (open in Instruments) and prints a kernel summary (profile_summary.py).
b=${1:?build}; xml=${2:?xml}; secs=${3:-6}; shift 3 2>/dev/null
here=$(cd "$(dirname "$0")" && pwd)
"$here/algo_first.sh"
until mkdir "$here/.gpujob" 2>/dev/null; do sleep 10; done
mkdir -p "$here/profiles"; name=$(basename "$xml" .xml)
out="$here/profiles/$b-$name.trace"; rm -rf "$out"
work=$(mktemp -d); cd "$work"
touch "$here/BENCHING"; trap 'rm -f "$here/BENCHING"; rmdir "$here/.gpujob"' EXIT
env "$@" xcrun xctrace record --template 'Metal System Trace' --instrument 'Metal GPU Counters' --time-limit ${secs}s \
  --output "$out" --launch -- "$HOME/personal/openEMS/installs/oems-$b/bin/openEMS" "$xml" --engine=gpu -v > "$work/xctrace.log" 2>&1
tail -3 "$work/xctrace.log"
echo "$out"
