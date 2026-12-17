#!/bin/bash
# Build the working tree as oems-<name>, then set up the flex model (fine <step>) with oems-base (master) and
# oems-<name>: setup time, operator dump and short-run probes compared bit for bit. Waits for the algorithm thread.
#   perf/setup_job.sh <name> <fine> [nrts]
name=${1:?name}; fine=${2:-0.5}; nrts=${3:-200}
P=$(cd "$(dirname "$0")" && pwd); A=$HOME/personal/openEMS/src/openEMS-algo/perf; I=$HOME/personal/openEMS/installs
py=$HOME/opt/openEMS-native/venv/bin/python
algo_waiting() { pgrep -f "openEMS-algo/perf/.*guard.sh" >/dev/null || [ -n "$(ls -A "$A/algo-busy" 2>/dev/null)" ]; }
while true; do
  while algo_waiting; do sleep 30; done
  until mkdir "$P/.gpujob" 2>/dev/null; do sleep 10; done
  algo_waiting || break
  rmdir "$P/.gpujob"; sleep 60
done
trap 'rm -f "$P/BENCHING"; rmdir "$P/.gpujob"' EXIT
touch "$P/BENCHING"
[ -n "$SKIPBUILD" ] || "$P/build.sh" "$name" || exit 1
W=$HOME/personal/openEMS/runs/setup; mkdir -p $W
for b in ${BUILDS:-base $name}; do
  rm -rf $W/${b}_$fine
  /usr/bin/time -l env DYLD_LIBRARY_PATH=$I/oems-$b/lib $py "$P/setup_check.py" --fine $fine --nrts $nrts $([ -n "$NODUMP" ] || echo --dump) --dir $W/${b}_$fine > $W/${b}_$fine.txt 2>&1
  echo "== $b"; grep -E "^LOG|maximum resident|real" $W/${b}_$fine.txt | head -12
done
echo "== compare"
for f in $(cd $W/base_$fine/sim && ls); do
  if [ -f "$W/${name}_$fine/sim/$f" ]; then cmp -s "$W/base_$fine/sim/$f" "$W/${name}_$fine/sim/$f" && echo "same $f" || echo "DIFF $f"; else echo "MISSING $f"; fi
done
