#!/bin/bash
# run_gpu4.sh: rerun of the cfl:50:200 MILP step of run_gpu3.sh, which died with cudaErrorMemoryAllocation
# while another user process outside the lock grew to 63 GB of GPU memory.
source ~/cudax_bench/cudax_env.sh
cd "$(dirname "$0")"; mkdir -p logs
export LD_PRELOAD=$PWD/cudss07/lib/libcudss.so.0
echo "=== $(date -Is) MILP1 rerun"
~/cudax_bench/gpurun.sh logs/milp_gpu_cudss07.log bash -c "timeout 900 python lp_bench.py cfl:50:200 cuopt --tl 60 --rounds 5"
echo "=== $(date -Is) done"
