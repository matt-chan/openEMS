#!/bin/bash
# box_local.sh: the PETG-vacuum flex at 0.2 mm with one 0.1 mm box at a time (feed, band middle, open end)
cd "$(dirname "$0")"
B=$HOME/personal/openEMS/installs/oems-algo-sub2/lib
for spec in "feed;-13,-8,9.5,11.5,7,12.5" "mid;-5,-1,-11.5,-7.5,17.8,21.8" "end;11.5,15.5,3,7,26.8,30.8"; do
	name=${spec%%;*}; bb=${spec#*;}
	echo "== $name $bb"
	../guard.sh ./oems_watch.sh /usr/bin/env DYLD_LIBRARY_PATH=$B "FLEX_BOXFINE=0.1;$bb" $HOME/opt/openEMS-native/venv/bin/python -u flex_sheet.py --sheet --fine 0.2 --vacuum petg --engine gpu --out runs/flex_vac_petg_box_$name.json 2>&1 | grep -aE "^flex sheet|WATCHDOG|Traceback"
done
