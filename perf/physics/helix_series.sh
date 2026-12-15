#!/bin/bash
# loretta_helix.py over meshes and methods, each run after the speed thread's benchmark lock clears
#   helix_series.sh <build> <h,...> <stair|conf,...>
here=$(cd "$(dirname "$0")" && pwd)
build=$1; IFS=, read -ra hs <<< "$2"; IFS=, read -ra ms <<< "$3"
mkdir -p "$here/runs/helix"
for h in "${hs[@]}"; do for m in "${ms[@]}"; do
  while [ -e ~/personal/openEMS/src/openEMS-fast/perf/BENCHING ]; do sleep 20; done
  c=""; [ "$m" = conf ] && c=--conformal
  DYLD_LIBRARY_PATH=$HOME/personal/openEMS/installs/oems-$build/lib TMPDIR=${TMPDIR:-/tmp} ~/opt/openEMS-native/venv/bin/python "$here/loretta_helix.py" \
    --h $h $c --out "$here/runs/helix/${build}_${m}_h$h.json" 2>&1 | grep -E "^helix|Error|rror:"
done; done
