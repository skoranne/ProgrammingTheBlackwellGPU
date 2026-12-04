#!/bin/bash
# run_all.sh : all CCCL measurements on spark-bc08. GPU runs go through the CUDA-X GPU lock (gpurun.sh),
# which logs the co-tenants and the load average; CPU runs log the load average before and after.
# Output: $OUT/*.log (copied to book/artifacts/gb10/cudax/cccl/).
cd "$(dirname "$0")"
source ~/cudax_bench/cudax_env.sh
OUT=${OUT:-$HOME/cudax_bench/cccl/out}
mkdir -p "$OUT"
G=~/cudax_bench/gpurun.sh
COOP=$HOME/cudax_bench/cccl/pycoop100   # pip install --target $COOP --no-deps cuda-cccl==1.0.0
cpurun() { local log=$1; shift
  { echo "### $(date -Is) cmd: $*"; echo "### load before: $(cat /proc/loadavg)"; } >> "$log"
  "$@" 2>&1 | tee -a "$log"; echo "### load after: $(cat /proc/loadavg)" >> "$log"; }
nvidia-smi -q -d CLOCK,MEMORY,UTILIZATION > "$OUT/nvidia_smi_q.txt" 2>&1
if [ "${1:-gpu}" = gpu ]; then
  $G $OUT/gpu_big.log bin/cccl_bench big 20 24 7
  $G $OUT/gpu_big.log bin/cccl_bench big 26 28 7
  $G $OUT/gpu_big_c35.log bin/cccl_bench_c35 big 20 24 7
  $G $OUT/gpu_big_c35.log bin/cccl_bench_c35 big 26 28 7
  $G $OUT/gpu_small.log bin/cccl_bench small 7
  $G $OUT/gpu_small35.log bin/cccl35_env 7
  $G $OUT/gpu_seg.log bin/cccl_bench seg 7
  $G $OUT/gpu_fused.log bin/cccl_bench fused 7
  $G $OUT/libcuxx_hist.log bin/libcuxx hist 7
  $G $OUT/libcuxx_ping.log bin/libcuxx ping 20000
  $G $OUT/libcuxx_tile.log bin/libcuxx tile 7
  for lg in 22 24 26; do $G $OUT/own_sort_gpu.log bin/sort_gpu $lg; done
  $G $OUT/py_bench.log python cccl_py.py bench 20 28 7
  for rep in 1 2 3; do
    for c in cc_reduce cc_reduce_pyop cc_scan cc_sort cupy_reduce cupy_scan cupy_sort; do
      d=$(mktemp -d); CUPY_CACHE_DIR=$d $G $OUT/py_first_cold.log python cccl_py.py first $c; rm -rf "$d"
      $G $OUT/py_first_warm.log python cccl_py.py first $c
    done
  done
  PYTHONPATH=$COOP $G $OUT/coop_softmax.log python coop_softmax.py 7
fi
if [ "${1:-gpu}" = cpu ]; then
  cpurun $OUT/cpu_big.log bin/cccl_cpu big 20 28 5
  cpurun $OUT/cpu_seg.log bin/cccl_cpu seg 5
  cpurun $OUT/cpu_fused.log bin/cccl_cpu fused 5
fi
