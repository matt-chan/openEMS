#!/bin/bash
# The correctness gate of a build ~/personal/openEMS/installs/oems-<name>, see perf/README.md.
#   perf/validate.sh <name> [--arith]
# 1. python/Tests/Engine_Compare.py on the build's library: every engine against the basic engine on 26
#    models (Metal within 1e-4 of the peak, blocked runs bit-identical to flat ones, ...).
# 2. Metal against the reference backend (the same kernels on the CPU): the same deviation as the baseline
#    build in every case (validation/base.txt), or with --arith (a change that rounds differently on
#    purpose) within 1e-5. bench.sh adds a bit comparison of the probes of both builds.
# Exits non-zero on a failure; the log goes to perf/validation/<name>.txt
set -o pipefail
name=${1:?name}; arith=${2:-}
here=$(cd "$(dirname "$0")" && pwd)
py=$HOME/opt/openEMS-native/venv/bin/python
"$here/algo_first.sh"
mkdir -p "$here/validation"
log="$here/validation/$name.txt"
work=$(mktemp -d)
cd "$work"
echo "== Engine_Compare.py, $name $(date '+%F %T')" > "$log"
TMPDIR="$work" DYLD_LIBRARY_PATH="$HOME/personal/openEMS/installs/oems-$name/lib" OPENEMS_ENGINE=${OPENEMS_ENGINE:-} \
  "$py" "$here/../python/Tests/Engine_Compare.py" >> "$log" 2>&1
rc=$?
rm -rf "$work"
if [ $rc -ne 0 ] || [ "$(tail -1 "$log")" != "PASS" ]; then
  echo "FAIL: Engine_Compare.py ($log)"; grep -m3 FAIL "$log"; exit 1
fi
npass=$(grep -c '^PASS \[' "$log")
dev=$(grep 'Metal backend on the cell model' "$log" | sed -E 's/.*deviation ([0-9.e+-]+) .*/\1/')
ndev=$(echo "$dev" | grep -c .)
worst=$(echo "$dev" | sort -g | tail -1)
if [ "$ndev" -lt 20 ]; then echo "FAIL: Metal ran in only $ndev cases"; exit 1; fi
# the deviation of Metal from the reference backend, case by case: the baseline's exactly (the same
# float operations in the same order), or with --arith within 1e-5 (CELL_MODEL_RTOL)
sig() { grep -E 'Testing case|Metal backend on the cell model' "$1" | paste - - | sed -E 's/Testing case: ([a-z_0-9]+).*deviation ([0-9.e+-]+) .*/\1 \2/'; }
if [ "$arith" = "--arith" ]; then
  awk -v w="$worst" 'BEGIN{exit !(w<=1e-5)}' || { echo "FAIL: Metal deviates $worst from the reference backend"; exit 1; }
  same="within 1e-5"
else
  if ! diff <(sig "$here/validation/base.txt") <(sig "$log") > /dev/null; then
    echo "FAIL: Metal results differ from the baseline build:"; diff <(sig "$here/validation/base.txt") <(sig "$log"); exit 1
  fi
  same="identical to the baseline in every case"
fi
worst_basic=$(grep -E '^  Metal backend: max. deviation' "$log" | sed -E 's/.*deviation ([0-9.e+-]+) .*/\1/' | sort -g | tail -1)
echo "PASS: $npass cases; Metal vs reference backend max $worst in $ndev cases ($same); Metal vs basic engine max $worst_basic" | tee -a "$log"
