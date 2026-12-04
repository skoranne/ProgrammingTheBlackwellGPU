#!/bin/bash
# build.sh : build the signal-family benchmarks on spark-bc08 (source ~/cudax_bench/cudax_env.sh first)
set -e
cd "$(dirname "$0")"
SP=$CONDA_PREFIX/lib/python3.12/site-packages
MDX=$SP/nvidia/mathdx
NV="nvcc -O3 -std=c++17 -arch=sm_121"
$NV fft_bench.cu -lcufft -o fft_bench
g++ -O3 -std=c++17 -fopenmp -I$NVPL_ROOT/include fft_nvpl.cpp -L$NVPL_ROOT/lib -l:libnvpl_fftw.so.0 -Wl,-rpath,$NVPL_ROOT/lib -o fft_nvpl
# SAR range compression: LTO callback (fatbin with LTO-IR) + cuFFTDx (header-only, MathDx)
# (linked against the pip cuFFT 12.5: LTO callbacks fail with the system cuFFT 12.0; run with
#  LD_LIBRARY_PATH=$SP/nvidia/cu13/lib so that cuFFT also finds the pip nvJitLink 13.5)
C13=$SP/nvidia/cu13
nvcc -gencode=arch=compute_121,code=lto_121 -dc -fatbin sar_cb.cu -o sar_cb.fatbin
$NV -I$MDX/include -I$MDX/external/cutlass/include sar_fft.cu -L$C13/lib -l:libcufft.so.12 -Wl,-rpath,$C13/lib -o sar_fft
g++ -O3 -std=c++17 -fopenmp -I$NVPL_ROOT/include sar_nvpl.cpp -L$NVPL_ROOT/lib -l:libnvpl_fftw.so.0 -Wl,-rpath,$NVPL_ROOT/lib -o sar_nvpl
$NV curand_bench.cu -lcurand -o curand_bench
g++ -O3 -std=c++17 -I$NVPL_ROOT/include rand_nvpl.cpp -L$NVPL_ROOT/lib -l:libnvpl_rand_mt.so.0 -Wl,-rpath,$NVPL_ROOT/lib -o rand_nvpl
$NV npp_bench.cu -lnppc -lnppicc -lnppif -lnppig -lnppist -lnppisu -o npp_bench
$NV nvjpeg_c.cu -lnvjpeg -o nvjpeg_c
$NV -I$NVCOMP_ROOT/include nvcomp_c.cu -L$NVCOMP_ROOT/lib -lnvcomp -o nvcomp_c
