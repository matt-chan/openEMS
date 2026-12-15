#!/bin/bash
# Build the working tree of this worktree and install it into ~/personal/openEMS/installs/oems-<name>.
#   perf/build.sh <name>
set -e
name=${1:?name}
src=$(cd "$(dirname "$0")/.." && pwd)
pre=$HOME/opt/openEMS-native     # CSXCAD, fparser, tinyxml (left untouched)
mkdir -p "$src/build-cand"
cd "$src/build-cand"
if [ ! -f CMakeCache.txt ]; then
  cmake .. -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$HOME/personal/openEMS/installs/oems-$name" \
    -DFPARSER_ROOT_DIR="$pre" -DCSXCAD_ROOT_DIR="$pre" -DCMAKE_PREFIX_PATH="$pre" -DTinyXML_ROOT_DIR="$pre" \
    -DOPENEMS_BUILD_TESTS=ON > cmake.log
fi
cmake -DCMAKE_INSTALL_PREFIX="$HOME/personal/openEMS/installs/oems-$name" . > /dev/null
make -j14 > make.log 2>&1 || { tail -30 make.log; exit 1; }
# (no offline compile of the Metal kernels, make metal_check: this Mac has no Metal toolchain; the backend
# compiles them at run time, and validate.sh fails on a kernel that does not compile)
make install > /dev/null
ctest --output-on-failure > ctest.log 2>&1 || { tail -30 ctest.log; exit 1; }
echo "installed $HOME/personal/openEMS/installs/oems-$name ($(git -C "$src" rev-parse --short HEAD)$(git -C "$src" diff --quiet || echo +dirty))"
