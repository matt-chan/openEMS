#!/bin/bash
# palace_watch.sh <config.json> <np> [palace launcher]
# Run Palace on <np> ranks; stop it if free + inactive memory falls under 2.5 GB (this Mac has 36 GB).
B=${3:-$HOME/personal/openEMS/installs/palace/bin/palace}
export PATH=/opt/homebrew/bin:$PATH
cd "$(dirname "$1")"
tag=$(basename "$(dirname "$1")")
/usr/bin/time -l "$B" -np "$2" "$1" 2>&1 &
P=$!
while kill -0 $P 2>/dev/null; do
	f=$(vm_stat | awk '/free|inactive|speculative/ {s+=$NF} END {print int(s*16384/2^20)}')
	if [ "$f" -lt 2500 ]; then
		echo "WATCHDOG: free memory $f MB, stopping Palace"
		pkill -f "prterun.*$tag"
	fi
	sleep 5
done
wait $P
