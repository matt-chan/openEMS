#!/bin/bash
# Variants of one build by environment (bench.py --variant), gated like bench.sh.
#   perf/variants.sh <name> <tag> [bench.py options incl. --variant NAME:VAR=VAL ...]
set -e -o pipefail
name=${1:?name}; tag=${2:?tag}; shift 2
here=$(cd "$(dirname "$0")" && pwd)
py=$HOME/opt/openEMS-native/venv/bin/python
mkdir -p "$here/runs"
dir="$here/runs/$(date +%m%d-%H%M)-$name-$tag"
"$here/algo_first.sh"; touch "$here/BENCHING"; "$here/idle.sh" wait "${IDLE_MAX:-100}" "${IDLE_TIMEOUT:-1800}" | tee "$dir.load" || { rm -f "$here/BENCHING"; exit 1; }
"$here/idle.sh" watch "$dir.load" & watcher=$!
# the lock other work on this Mac honours (no heavy jobs while it exists)
echo "$$ $(date '+%F %T') $dir" > "$here/BENCHING"
trap 'kill $watcher 2>/dev/null || true; rm -f "$here/BENCHING"' EXIT
"$py" "$here/../benchmark/bench.py" run --engine gpu --repeat 3 --openems "$HOME/opt/oems-$name/bin/openEMS" \
  --workdir "$dir" "$@" > "$dir.log" 2>&1 || true
kill $watcher 2>/dev/null || true
awk 'NF==2 {s+=$2; n++; if ($2>m) m=$2} END {printf "background CPU during the run: mean %.0f%%, max %.0f%% (100%% = one core)\n", s/n, m}' "$dir.load" | tee -a "$dir.log"
sed -n '/^compare /,$p' "$dir.log"
