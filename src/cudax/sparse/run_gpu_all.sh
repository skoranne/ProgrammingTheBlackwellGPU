#!/bin/bash
# run_gpu_all.sh [bundles...]: every GPU bundle of the sparse section, each under the GPU lock
cd ~/cudax_bench/sparse
# four lock acquisitions of a few minutes each (the queue for the lock was long)
for b in "g96_1 spmv g128_1" "lt cunls1" "small2 g96_2 g128_2" "amgxstats sm75 cunls2"; do
  ~/cudax_bench/gpurun.sh logs/gpu_${b// /+}.log bash bundles.sh $b > /dev/null 2>&1
done
echo ALLDONE >> logs/gpu_status.txt
