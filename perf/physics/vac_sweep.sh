#!/bin/bash
# vac_sweep.sh "<fines>" <materials>: the flex with these materials made vacuum, conformal sheet, algo build
cd "$(dirname "$0")"
B=$HOME/personal/openEMS/installs/oems-algo-sub2/lib
for f in $1; do
	../guard.sh ./oems_watch.sh /usr/bin/env DYLD_LIBRARY_PATH=$B $HOME/opt/openEMS-native/venv/bin/python -u flex_sheet.py --sheet --fine $f --vacuum $2 --engine gpu --out runs/flex_vac_${2//,/_}${FLEX_CONFORMAL_METAL:+_cm}_f$f.json 2>&1 | grep -aE "^flex sheet|WATCHDOG|Traceback"
done
