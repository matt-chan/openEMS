#!/bin/bash
# Run a command, but freeze it (SIGSTOP on its process group) while the speed thread's benchmark lock
# ~/opt/src/openEMS-fast/perf/BENCHING exists, and wait for the lock to clear before starting.
#   perf/guard.sh <command> [args...]
lock=$HOME/opt/src/openEMS-fast/perf/BENCHING
while [ -e "$lock" ]; do sleep 5; done
set -m
"$@" &
pid=$!
stopped=0
while kill -0 $pid 2>/dev/null; do
  if [ -e "$lock" ] && [ $stopped = 0 ]; then kill -STOP -$pid 2>/dev/null; stopped=1; echo "guard: paused for benchmark $(date +%T)" >&2
  elif [ ! -e "$lock" ] && [ $stopped = 1 ]; then kill -CONT -$pid 2>/dev/null; stopped=0; echo "guard: resumed $(date +%T)" >&2; fi
  sleep 1
done
wait $pid
