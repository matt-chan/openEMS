#!/bin/bash
# The real workload: the loretta flex-helix antenna (cases/loretta_flex.xml, 7.1 M cells, conducting
# sheets, lumped port, NF2FF box), 4000 timesteps, whole process timed (setup, dumps, probes).
#   perf/realcase.sh <name> [engine=gpu] [repeat=3] [extra openEMS args]
# Prints wall seconds and MC/s per run; the run directories stay in /tmp/realcase-<name>-<engine>-<n>.
name=${1:?name}; engine=${2:-gpu}; rep=${3:-3}; shift 3 2>/dev/null
here=$(cd "$(dirname "$0")" && pwd)
for n in $(seq 1 $rep); do
  d=${TMPDIR:-/tmp}/realcase-$name-$engine-$n; rm -rf "$d"; mkdir -p "$d"; cd "$d"
  t0=$(python3 -c 'import time; print(time.time())')
  "$HOME/personal/openEMS/installs/oems-$name/bin/openEMS" "$here/cases/loretta_flex.xml" --engine=$engine "$@" > log.txt 2>&1
  rc=$?
  t1=$(python3 -c 'import time; print(time.time())')
  printf "%s %s run %d: rc %d wall %.1f s, %s\n" "$name" "$engine" $n $rc $(echo "$t1 - $t0" | bc) "$(grep -o 'Speed: [0-9.]* MCells/s' log.txt | tail -1)"
done
