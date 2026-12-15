#!/bin/bash
# Background load gate for benchmarks: the %CPU of all processes but openEMS and this benchmark's python.
#   perf/idle.sh wait [max%] [timeout s]  wait until the background stays under max% (default 50, i.e. half a core) for 30 s
#   perf/idle.sh watch <file>             sample it every 5 s into <file> until killed
load() { ps -Ao pcpu=,command= | awk '$0 !~ /openEMS-fast\/perf|opt\/oems-|ps -Ao|awk / {s+=$1} END {printf "%.0f\n", s}'; }
gpu() { ioreg -r -d 1 -c IOAccelerator | grep -o '"Device Utilization %"=[0-9]*' | head -1 | cut -d= -f2; }
# (only this benchmark's own processes are left out: any other openEMS or python run counts as load)
case $1 in
wait)
  max=${2:-50}; timeout=${3:-3600}; t0=$(date +%s); ok=0
  while [ $ok -lt 6 ]; do
    l=$(load); if [ "$l" -le "$max" ]; then ok=$((ok+1)); else ok=0; fi
    if [ $(( $(date +%s)-t0 )) -gt "$timeout" ]; then echo "busy: background ${l}% after ${timeout}s"; exit 1; fi
    sleep 5
  done; echo "idle: background ${l}%";;
watch)
  # time, background CPU %, GPU busy % (IOAccelerator "Device Utilization %")
  while true; do echo "$(date +%T) $(load) $(gpu)" >> "$2"; sleep 5; done;;
esac
