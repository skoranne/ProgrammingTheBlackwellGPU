#!/bin/bash
# build.sh : build the CCCL experiments on spark-bc08 (GB10, sm_121) into ./bin.
# CCCL 3.0.1 is the copy in the CUDA 13.0 toolkit (/usr/local/cuda-13.0/include/cccl), used by nvcc by default.
# oneTBB headers: libtbb-dev 2021.11 (Ubuntu) unpacked with `apt-get download libtbb-dev; dpkg-deb -x`
# into $TBB (no root needed); the runtime libtbb.so.12 of the system is used.
set -e
cd "$(dirname "$0")"
mkdir -p bin
TBB=${TBB:-$HOME/cudax_bench/cccl/deb/root/usr/include}
NVCC=/usr/local/cuda-13.0/bin/nvcc
FL="-O3 -std=c++17 -arch=sm_121 --extended-lambda"
$NVCC $FL cccl_bench.cu -o bin/cccl_bench
$NVCC $FL libcuxx.cu -o bin/libcuxx
g++ -O3 -std=c++17 -mcpu=native -I"$TBB" -DCCCL_CPU_ONLY cccl_cpu.cpp -o bin/cccl_cpu -l:libtbb.so.12 -lpthread
# the book's own bitonic sort (src/bench/sort.cpp), rebuilt for sm_121
$NVCC -O3 -arch=sm_121 -x cu ../../bench/sort.cpp -I../../bench -o bin/sort_gpu
# CCCL 3.5.0: the headers of the pip wheel nvidia-cuda-cccl 13.3.5 (conda env cudax), put before the toolkit's copy
C35=${C35:-$HOME/miniconda3/envs/cudax/lib/python3.12/site-packages/nvidia/cu13/include/cccl}
$NVCC $FL -I"$C35" cccl35_env.cu -o bin/cccl35_env
$NVCC $FL -I"$C35" cccl_bench.cu -o bin/cccl_bench_c35
