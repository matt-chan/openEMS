#!/bin/bash
# oems_watch.sh <command...>: run an openEMS job, stopping it if free memory drops under 2.5 GB
"$@" &
P=$!
while kill -0 $P 2>/dev/null; do
	f=$(vm_stat | awk '/free|inactive|speculative/ {s+=$NF} END {print int(s*16384/2^20)}')
	if [ "$f" -lt 2500 ]; then echo "WATCHDOG: free memory $f MB, stopping"; pkill -P $P; kill $P; fi
	sleep 5
done
wait $P
