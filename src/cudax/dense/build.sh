#!/bin/bash
# build.sh: build every program of the dense family on spark-bc08 (source ~/cudax_bench/cudax_env.sh first)
set -e
SP=$CONDA_PREFIX/lib/python3.12/site-packages
NV="nvcc -O3 -arch=sm_121 -std=c++17"
$NV gemm_prec.cu -lcublasLt -lcublas -o gemm_prec
$NV gemm_epilogue.cu -lcublasLt -o gemm_epilogue
$NV cusolver_bench.cu -lcusolver -lcublas -o cusolver_bench
$NV --expt-relaxed-constexpr batched_dx.cu -I$SP/nvidia/mathdx/include -I$SP/nvidia/mathdx/external/cutlass/include -lcublas -o batched_dx
$NV cutensor_bench.cu -I$SP/cutensor/include -L$SP/cutensor/lib -l:libcutensor.so.2 -Xlinker -rpath=$SP/cutensor/lib -lcublas -o cutensor_bench
$NV cudnn_conv.cu -lcudnn -o cudnn_conv
P=$SP/nvpl
gcc -O3 -fopenmp nvpl_dense.c -I$P/include -L$P/lib -l:libnvpl_blas_lp64_gomp.so.0 -l:libnvpl_blas_core.so.0 \
    -l:libnvpl_lapack_lp64_gomp.so.0 -l:libnvpl_lapack_core.so.0 -lm -Wl,-rpath,$P/lib -o nvpl_dense
gcc -O3 -fopenmp nvpl_tensor_bench.c -I$P/include -L$P/lib -l:libnvpl_tensor.so.0 -lm -Wl,-rpath,$P/lib -o nvpl_tensor_bench
