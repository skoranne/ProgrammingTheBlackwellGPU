#!/bin/bash
# NVPL from pip (nvpl-* wheels) has only .so.0 files: link them by full name
P=~/miniconda3/envs/cudax/lib/python3.12/site-packages/nvpl
gcc -O2 nvpl_smoke.c -I$P/include -L$P/lib -l:libnvpl_blas_lp64_gomp.so.0 -l:libnvpl_blas_core.so.0 -l:libnvpl_lapack_lp64_gomp.so.0 -l:libnvpl_lapack_core.so.0 \
    -l:libnvpl_fftw.so.0 -l:libnvpl_rand.so.0 -fopenmp -lm -Wl,-rpath,$P/lib -o nvpl_smoke
