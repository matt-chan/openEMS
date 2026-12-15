#!/bin/bash
# A/B speed of two builds on the Metal engine, interleaved (benchmark/bench.py), see perf/README.md.
#   perf/bench.sh <base> <cand> [bench.py options, e.g. --size S,M --cases ideal,pml]
# The result goes to perf/runs/<date>-<base>-vs-<cand>/, the table to perf/LOG.md by hand.
set -e -o pipefail
base=${1:?base}; cand=${2:?cand}; shift 2
here=$(cd "$(dirname "$0")" && pwd)
py=$HOME/opt/openEMS-native/venv/bin/python
dir="$here/runs/$(date +%m%d-%H%M)-$base-vs-$cand"
mkdir -p "$here/runs"
"$here/algo_first.sh"; touch "$here/BENCHING"; "$here/idle.sh" wait "${IDLE_MAX:-100}" "${IDLE_TIMEOUT:-1800}" | tee "$dir.load" || { rm -f "$here/BENCHING"; exit 1; }
"$here/idle.sh" watch "$dir.load" & watcher=$!
# the lock other work on this Mac honours (no heavy jobs while it exists)
echo "$$ $(date '+%F %T') $dir" > "$here/BENCHING"
trap 'kill $watcher 2>/dev/null || true; rm -f "$here/BENCHING"' EXIT
"$py" "$here/../benchmark/bench.py" run --engine gpu --size S,M,L --repeat 3 \
  --openems "$HOME/opt/oems-$base/bin/openEMS" --label "$base" \
  --openems "$HOME/opt/oems-$cand/bin/openEMS" --label "$cand" \
  --workdir "$dir" "$@" > "$dir.log" 2>&1 || true
kill $watcher 2>/dev/null || true
awk 'NF==2 {s+=$2; n++; if ($2>m) m=$2} END {printf "background CPU during the run: mean %.0f%%, max %.0f%% (100%% = one core)\n", s/n, m}' "$dir.load" | tee -a "$dir.log"
sed -n '/^case /,$p' "$dir.log"
