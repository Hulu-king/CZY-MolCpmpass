#!/usr/bin/env bash
# Reproduce the separate local GROMACS–CP2K backend; does not replace CUDA GROMACS.
set -euo pipefail
wb_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"
wb_prefix="$wb_root/runtime/workbench-env"
wb_source="$wb_root/packaging/workbench/gromacs-2026.1"
wb_build="$wb_root/packaging/workbench/gromacs-build"
[[ -d "$wb_source" ]] || tar -xzf "$wb_root/packaging/workbench/gromacs-2026.1.tar.gz" -C "$wb_root/packaging/workbench"
export MPICH_CC=/usr/bin/gcc MPICH_CXX=/usr/bin/g++ MPICH_FC=/usr/bin/gfortran
export PKG_CONFIG_PATH="$wb_prefix/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
export LD_LIBRARY_PATH="$wb_prefix/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
cmake -S "$wb_source" -B "$wb_build" \
  -DCMAKE_INSTALL_PREFIX="$wb_root/runtime/gromacs-qmmm" -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_C_COMPILER=/usr/bin/gcc -DCMAKE_CXX_COMPILER=/usr/bin/g++ -DCMAKE_Fortran_COMPILER=/usr/bin/gfortran \
  -DCMAKE_PREFIX_PATH="$wb_prefix" -DMPI_C_COMPILER="$wb_prefix/bin/mpicc" \
  -DMPI_CXX_COMPILER="$wb_prefix/bin/mpicxx" -DMPI_Fortran_COMPILER="$wb_prefix/bin/mpifort" \
  -DGMX_CP2K=ON -DCP2K_DIR="$wb_prefix/lib" -DGMX_DOUBLE=ON -DGMX_MPI=ON -DGMX_GPU=OFF \
  -DGMXAPI=OFF -DGMX_NNPOT=OFF -DGMX_FFT_LIBRARY=fftw3 -DGMX_BUILD_UNITTESTS=ON \
  -DGMX_INSTALL_NBLIB_API=OFF -DGMX_BUILD_OWN_FFTW=OFF \
  -DCMAKE_INSTALL_RPATH="$wb_prefix/lib;$wb_root/runtime/gromacs-qmmm/lib"
cmake --build "$wb_build" --target gmx --parallel "${CZY_WORKBENCH_BUILD_JOBS:-12}"
cmake --install "$wb_build"
