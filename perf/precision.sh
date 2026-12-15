#!/bin/bash
# Accuracy of fp16/bf16 field storage (OPENEMS_METAL_PRECISION, rounding emulation) against fp32 on the
# physics checks; prints one line per run. perf/precision.sh <build>
b=${1:?build}
here=$(cd "$(dirname "$0")" && pwd)
"$here/algo_first.sh"
until mkdir "$here/.gpujob" 2>/dev/null; do sleep 10; done
py=$HOME/opt/openEMS-native/venv/bin/python
touch "$here/BENCHING"; trap 'rm -f "$here/BENCHING"; rmdir "$here/.gpujob"' EXIT
cd "${TMPDIR:-/tmp}"
for P in fp32 fp16 bf16; do
  for h in 2 1; do OPENEMS_METAL_PRECISION=$P DYLD_LIBRARY_PATH=$HOME/personal/openEMS/installs/oems-$b/lib "$py" "$here/physics/cavity.py" --h $h --engine gpu 2>&1 | grep '^cavity' | sed "s/^/$P /"; done
  for h in 0.5 0.25; do OPENEMS_METAL_PRECISION=$P DYLD_LIBRARY_PATH=$HOME/personal/openEMS/installs/oems-$b/lib "$py" "$here/physics/slab.py" --h $h --engine gpu 2>&1 | grep '^slab' | sed "s/^/$P /"; done
done
