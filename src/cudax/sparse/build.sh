#!/bin/bash
# build.sh: compile the sparse-family experiments on spark-bc08 (source ~/cudax_bench/cudax_env.sh first)
set -e
cd "$(dirname "$0")"
NV="nvcc -O3 -std=c++17 -arch=sm_121"
CU=$CUDAX_PIP_NVIDIA/cu13
$NV poisson_gpu.cu -o poisson_gpu -I$CUDSS_ROOT/include -I$AMGX_ROOT/include \
    -L$CUDSS_ROOT/lib -L$AMGX_ROOT/lib -lcudss -lamgxsh -lcusparse -lcublas \
    -Xlinker -rpath=$CUDSS_ROOT/lib
$NV spmv_gpu.cu -o spmv_gpu -lcusparse
$NV lt_bench.cu -o lt_bench -I$CU/include -L$CU/lib -l:libcusparseLt.so.0 -lcublas -Xlinker -rpath=$CU/lib
g++ -O3 -std=c++17 -fopenmp poisson_cpu.cpp -o poisson_cpu -I$NVPL_ROOT/include -L$NVPL_ROOT/lib \
    -l:libnvpl_sparse.so.0 -Xlinker -rpath=$NVPL_ROOT/lib
echo built
