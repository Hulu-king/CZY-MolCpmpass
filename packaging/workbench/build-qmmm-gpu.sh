#!/usr/bin/env bash
# Separate double-precision GROMACS + CUDA-accelerated CP2K. Existing CPU
# backends and the ordinary CUDA GROMACS installation are never overwritten.
set -euo pipefail
gpu_root="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/../.." && pwd)"
gpu_work="$gpu_root/packaging/workbench/gpu-20261029"
gpu_base="$gpu_root/runtime/workbench-env"
gpu_cuda="$gpu_root/runtime/cuda-qmmm"
gpu_prefix="$gpu_root/runtime/cp2k-gpu"
gpu_gmx="$gpu_root/runtime/gromacs-qmmm-gpu"
gpu_jobs="${CZY_QMMM_GPU_BUILD_JOBS:-10}"
export MPICH_CC=/usr/bin/gcc MPICH_CXX=/usr/bin/g++ MPICH_FC=/usr/bin/gfortran
export PATH="$gpu_work/python-tools/bin:$gpu_cuda/bin:$gpu_base/bin:$PATH"
export PYTHONPATH="$gpu_work/python-tools"
# nvcc uses the isolated host compiler's older glibc headers. Do not pass
# that compiler's sysroot library search paths to the system Fortran linker.
export CMAKE_CUDA_IMPLICIT_LINK_DIRECTORIES_EXCLUDE="$gpu_cuda/x86_64-conda-linux-gnu/sysroot/lib64;$gpu_cuda/x86_64-conda-linux-gnu/sysroot/usr/lib64;$gpu_cuda/x86_64-conda-linux-gnu/sysroot/lib;$gpu_cuda/x86_64-conda-linux-gnu/sysroot/usr/lib"
export LD_LIBRARY_PATH="$gpu_prefix/lib:$gpu_cuda/lib:$gpu_cuda/targets/x86_64-linux/lib:$gpu_base/lib${LD_LIBRARY_PATH:+:$LD_LIBRARY_PATH}"
export PKG_CONFIG_PATH="$gpu_prefix/lib/pkgconfig:$gpu_base/lib/pkgconfig${PKG_CONFIG_PATH:+:$PKG_CONFIG_PATH}"
gpu_common=(
  -G Ninja -DCMAKE_MAKE_PROGRAM="$gpu_cuda/bin/ninja"
  -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_LIBDIR:PATH=lib
  -DCMAKE_C_COMPILER=/usr/bin/gcc -DCMAKE_CXX_COMPILER=/usr/bin/g++
  -DCMAKE_Fortran_COMPILER=/usr/bin/gfortran
  -DCMAKE_CXX_FLAGS=-Wno-error=deprecated-declarations
  -DMPI_C_COMPILER="$gpu_base/bin/mpicc"
  -DMPI_CXX_COMPILER="$gpu_base/bin/mpicxx"
  -DMPI_Fortran_COMPILER="$gpu_base/bin/mpifort"
  -DCMAKE_CUDA_COMPILER="$gpu_cuda/bin/nvcc"
  -DCMAKE_CUDA_HOST_COMPILER="$gpu_cuda/bin/x86_64-conda-linux-gnu-g++"
  -DCUDAToolkit_ROOT="$gpu_cuda" -DCMAKE_CUDA_ARCHITECTURES=120
  -DCMAKE_PREFIX_PATH="$gpu_prefix;$gpu_base;$gpu_cuda"
  -DCMAKE_INSTALL_PREFIX="$gpu_prefix"
  -DCMAKE_INSTALL_RPATH="$gpu_prefix/lib;$gpu_cuda/lib;$gpu_cuda/targets/x86_64-linux/lib;$gpu_base/lib"
)
gpu_stage="${1:-all}"
if [[ "$gpu_stage" == all || "$gpu_stage" == dbcsr ]]; then
  cmake -S "$gpu_work/dbcsr-2.10.0" -B "$gpu_work/dbcsr-build" "${gpu_common[@]}" \
    -DBUILD_SHARED_LIBS=ON -DUSE_MPI=ON -DUSE_MPI_F08=ON -DUSE_OPENMP=ON \
    -DUSE_ACCEL=cuda -DWITH_GPU=H100 -DBUILD_TESTING=ON -DWITH_EXAMPLES=OFF
  cmake --build "$gpu_work/dbcsr-build" --parallel "$gpu_jobs"
  cmake --install "$gpu_work/dbcsr-build"
fi
if [[ "$gpu_stage" == all || "$gpu_stage" == cp2k ]]; then
  cmake -S "$gpu_work/cp2k-2026.2" -B "$gpu_work/cp2k-build" "${gpu_common[@]}" \
    -DBUILD_SHARED_LIBS=ON -DCP2K_USE_EVERYTHING=OFF -DCP2K_BLAS_VENDOR=OpenBLAS \
    -DCP2K_USE_DBCSR_CONFIG=ON -DDBCSR_DIR="$gpu_prefix/lib/cmake/dbcsr" \
    -DCP2K_USE_ACCEL=CUDA -DCP2K_USE_MPI=ON -DCP2K_USE_MPI_F08=ON \
    -DCP2K_USE_FFTW3=ON -DCP2K_USE_LIBINT2=ON -DCP2K_USE_LIBXC=ON \
    -DCP2K_USE_LIBXS=ON -DCP2K_USE_LIBXSMM=ON -DCP2K_USE_PLUMED=ON \
    -DCP2K_USE_COSMA=ON -DCP2K_USE_ELPA=ON -DCP2K_ENABLE_ELPA_GPU=OFF \
    -DCP2K_USE_HDF5=ON -DCP2K_USE_SPGLIB=ON -DCP2K_USE_TREXIO=ON \
    -DCP2K_USE_LIBTORCH=ON -DCP2K_USE_SIRIUS=ON -DCP2K_USE_SPLA=ON \
    -DCP2K_USE_SPLA_GEMM_OFFLOADING=OFF
  cmake --build "$gpu_work/cp2k-build" --parallel "$gpu_jobs"
  cmake --install "$gpu_work/cp2k-build"
  ln -sfn cp2k.psmp "$gpu_prefix/bin/cp2k"
fi
if [[ "$gpu_stage" == all || "$gpu_stage" == gromacs ]]; then
  cmake -S "$gpu_root/packaging/workbench/gromacs-2026.1" -B "$gpu_work/gromacs-build" \
    "${gpu_common[@]}" -DCMAKE_INSTALL_PREFIX="$gpu_gmx" \
    -DGMX_CP2K=ON -DCP2K_DIR="$gpu_prefix/lib" -DGMX_DOUBLE=ON \
    -DGMX_MPI=ON -DGMX_GPU=OFF -DGMXAPI=OFF -DGMX_NNPOT=OFF \
    -DGMX_FFT_LIBRARY=fftw3 -DGMX_BUILD_UNITTESTS=ON -DGMX_INSTALL_NBLIB_API=OFF \
    -DGMX_BUILD_OWN_FFTW=OFF \
    -DCMAKE_INSTALL_RPATH="$gpu_gmx/lib;$gpu_prefix/lib;$gpu_cuda/lib;$gpu_cuda/targets/x86_64-linux/lib;$gpu_base/lib"
  cmake --build "$gpu_work/gromacs-build" --target gmx --parallel "$gpu_jobs"
  cmake --install "$gpu_work/gromacs-build"
fi
