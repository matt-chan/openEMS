#!/bin/bash
# Matt's rule (2026-12-15): the algorithm thread's queued or running jobs go first. Its jobs run under
# ~/personal/openEMS/src/openEMS-algo/perf/guard.sh, so wait while any guard.sh process exists (or the file
# ~/personal/openEMS/src/openEMS-algo/perf/QUEUED does, or the folder .../perf/algo-busy/ holds a file: one per
# queued or running job, the algorithm thread's own signal), checked every 10 s.
waited=0
busy() {
  pgrep -f 'openEMS-algo/perf/guard.sh' > /dev/null && return 0
  [ -e "$HOME/personal/openEMS/src/openEMS-algo/perf/QUEUED" ] && return 0
  [ -n "$(ls -A "$HOME/personal/openEMS/src/openEMS-algo/perf/algo-busy" 2>/dev/null)" ] && return 0
  return 1
}
while busy; do
  [ $waited -eq 0 ] && echo "waiting for the algorithm thread's jobs ($(date +%T))"
  waited=1; sleep 10
done
[ $waited -eq 1 ] && echo "algorithm thread idle ($(date +%T))"
exit 0
