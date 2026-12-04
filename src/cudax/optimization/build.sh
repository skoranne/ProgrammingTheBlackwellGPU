#!/bin/bash
# build.sh: build the C programs of the optimization section on spark-bc08 (after cudax_env.sh).
set -e
cd "$(dirname "$0")"
CUBQL=${CUBQL:-$HOME/OSS_DOWNLOADS/cuBQL}
SP=$CONDA_PREFIX/lib/python3.12/site-packages
# cuBQL: GPU half with nvcc (the builder is instantiated by the macro), CPU half with g++
g++ -O3 -std=c++17 -fopenmp -I$CUBQL -c cubql_cpu.cpp -o cubql_cpu.o
nvcc -O3 -std=c++17 -arch=sm_121 --extended-lambda -DCUBQL_GPU_BUILDER_IMPLEMENTATION=1 \
     -I$CUBQL -Xcompiler -fopenmp cubql_bench.cu cubql_cpu.o -o cubql_bench
# cuOpt C API: header and library from the libcuopt_mathopt wheel
gcc -O2 -I$SP/libcuopt_mathopt/include -I$SP/libcuopt_client/include cuopt_c_lp.c -o cuopt_c_lp \
    -L$SP/libcuopt_mathopt/lib64 -lcuopt_mathopt -Wl,-rpath,$SP/libcuopt_mathopt/lib64 -lm
