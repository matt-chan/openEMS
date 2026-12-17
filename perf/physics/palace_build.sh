#!/bin/bash
set -e
export PATH=/opt/homebrew/bin:$PATH
export OPENBLAS_DIR=/opt/homebrew/opt/openblas
export CMAKE_PREFIX_PATH=/opt/homebrew/opt/openblas:/opt/homebrew/opt/libomp
mkdir -p ~/personal/openEMS/build/palace && cd ~/personal/openEMS/build/palace
cmake ~/personal/openEMS/src/palace -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX=$HOME/personal/openEMS/installs/palace \
  -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx -DCMAKE_Fortran_COMPILER=mpif90 \
  -DPALACE_WITH_SLEPC=OFF -DPALACE_WITH_MAGMA=OFF -DPALACE_WITH_SUNDIALS=OFF -DPALACE_WITH_LIBXSMM=OFF \
  -DPALACE_WITH_SUPERLU=ON -DPALACE_WITH_ARPACK=ON -DBLA_VENDOR=OpenBLAS > cmake.log 2>&1
cmake --build . -- -j 10 > build.log 2>&1
ls ~/personal/openEMS/installs/palace/bin
