#!/bin/bash
# Run a job of the algorithmic thread. While it is queued or runs, the file
# ~/personal/openEMS/src/openEMS-algo/perf/algo-busy/<pid> exists: the speed thread takes no new benchmark lock
# while that folder is not empty (Matt, 2026-12-15: algorithmic runs go first). A benchmark already
# holding ~/personal/openEMS/src/openEMS-fast/perf/BENCHING is waited for, and the job's process tree is frozen
# (SIGSTOP) should one start anyway.
#   perf/guard.sh <command> [args...]
lock=$HOME/personal/openEMS/src/openEMS-fast/perf/BENCHING
busy=$(cd "$(dirname "$0")" && pwd)/algo-busy
mkdir -p "$busy"
echo "$(date '+%F %T') $*" > "$busy/$$"
trap 'rm -f "$busy/$$"' EXIT
tree() { local p; for p in $(pgrep -P "$1"); do tree "$p"; done; echo "$1"; }
while [ -e "$lock" ]; do sleep 5; done
"$@" &
pid=$!
stopped=0
while kill -0 $pid 2>/dev/null; do
  if [ -e "$lock" ] && [ $stopped = 0 ]; then kill -STOP $(tree $pid) 2>/dev/null; stopped=1; echo "guard: paused for benchmark $(date +%T)" >&2
  elif [ ! -e "$lock" ] && [ $stopped = 1 ]; then kill -CONT $(tree $pid) 2>/dev/null; stopped=0; echo "guard: resumed $(date +%T)" >&2; fi
  sleep 1
done
wait $pid
