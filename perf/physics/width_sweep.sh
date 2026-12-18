#!/bin/bash
# width_sweep.sh "<fines>" "<widths>" [tag]: the flex band's width against the mesh, conformal sheet, algo build
cd "$(dirname "$0")"
B=$HOME/personal/openEMS/installs/oems-algo-sub2/lib
for f in $1; do for w in $2; do
	../guard.sh ./oems_watch.sh /usr/bin/env DYLD_LIBRARY_PATH=$B $HOME/opt/openEMS-native/venv/bin/python -u flex_sheet.py --sheet --fine $f --bandw $w --engine gpu --out runs/flex_w${w}_f$f.json 2>&1 | grep -aE "^flex sheet|WATCHDOG|Traceback"
done; done
