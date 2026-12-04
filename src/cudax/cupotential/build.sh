#!/bin/bash
# build.sh: compile the kernels to LTO-IR with nvcc 13.5 (pip wheel in the cudax
# env), extract the device fatbin from NVIDIA's x86-64 cupo_math.cu.o, link both
# for sm_121 with nvJitLink 13.5, and build the host driver with g++ -fopenmp.
set -euo pipefail
source ~/cudax_bench/cudax_env.sh >/dev/null 2>&1
C=$SP/nvidia/cu13                      # nvcc / nvJitLink 13.5
CUPO=${CUPO:-$HOME/OSS_DOWNLOADS/cuPotential}
INC=$CUPO/include
cd "$(dirname "$0")"
mkdir -p x
# 1. the device code of cupo_math.cu.o lives in its __nv_relfatbin section
for v in standard fast_math; do
    python3 -I extract_fatbin.py "$CUPO/build/ltoir/$v/cupo_math.cu.o" "x/cupo_math_$v.fatbin"
done
# 2. our kernels as LTO-IR for compute_121
$C/bin/nvcc -std=c++17 -dc -O3 -gencode arch=compute_121,code=lto_121 -I"$INC" \
    cupo_kernels.cu -o x/kern_std.o
$C/bin/nvcc -std=c++17 -dc -O3 --use_fast_math -gencode arch=compute_121,code=lto_121 -I"$INC" \
    cupo_kernels.cu -o x/kern_fast.o
# 3. link with nvJitLink: our LTO-IR + the sm_120 LTO-IR of the fatbin -> sm_121 cubin
g++ -O2 -I$C/include ltolink.cpp -o x/ltolink -L$C/lib -l:libnvJitLink.so.13 -Wl,-rpath,$C/lib
x/ltolink -arch=sm_121 x/cupo_std.cubin x/kern_std.o x/cupo_math_standard.fatbin
x/ltolink -arch=sm_121 -ftz=1 -prec-div=0 -prec-sqrt=0 x/cupo_fast.cubin x/kern_fast.o x/cupo_math_fast_math.fatbin
# 4. host driver (driver API; CUDA 13.1 headers match the 13.0 driver)
g++ -O3 -fopenmp -std=c++17 -I/usr/local/cuda-13.1/include cupo_ewald.cpp -o x/cupo_ewald -lcuda
