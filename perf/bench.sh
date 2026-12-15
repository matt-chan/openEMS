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
# the algorithm thread first; then the lock and an idle machine. If the machine is not idle within 2 min,
# give the lock back and wait for the algorithm thread again (its jobs may have started meanwhile)
t0=$(date +%s)
# one GPU job of this thread at a time (bench, variants, profile, precision): an atomic mkdir lock
until mkdir "$here/.gpujob" 2>/dev/null; do sleep 10; done
trap 'rmdir "$here/.gpujob" 2>/dev/null' EXIT
while true; do
  "$here/algo_first.sh"; touch "$here/BENCHING"
  "$here/idle.sh" wait "${IDLE_MAX:-100}" 120 | tee "$dir.load" && break
  rm -f "$here/BENCHING"
  [ $(( $(date +%s)-t0 )) -gt "${IDLE_TIMEOUT:-7200}" ] && { echo "machine not idle for ${IDLE_TIMEOUT:-7200} s"; exit 1; }
  sleep 30
done
"$here/idle.sh" watch "$dir.load" & watcher=$!
# the lock other work on this Mac honours (no heavy jobs while it exists)
echo "$$ $(date '+%F %T') $dir" > "$here/BENCHING"
trap 'kill $watcher 2>/dev/null || true; rm -f "$here/BENCHING"; rmdir "$here/.gpujob" 2>/dev/null' EXIT
"$py" "$here/../benchmark/bench.py" run --engine gpu --size S,M,L --repeat 3 \
  --openems "$HOME/personal/openEMS/installs/oems-$base/bin/openEMS" --label "$base" \
  --openems "$HOME/personal/openEMS/installs/oems-$cand/bin/openEMS" --label "$cand" \
  --workdir "$dir" "$@" > "$dir.log" 2>&1 || true
kill $watcher 2>/dev/null || true
awk 'NF>=2 && $1 ~ /^[0-9]+:/ {s+=$2; n++; if ($2>m) m=$2; if (NF>=3) {g+=$3; ng++}} END {printf "background CPU during the run: mean %.0f%%, max %.0f%% (100%% = one core); GPU busy mean %.0f%% (incl. setup gaps)\n", s/n, m, (ng ? g/ng : -1)}' "$dir.load" | tee -a "$dir.log"
sed -n '/^case /,$p' "$dir.log"
