#!/bin/bash
# run_rerun.sh : second batch. The first seg/fused/small runs used a non-blocking stream, so the
# synchronous memset of the checks was not ordered with the timed work (two spurious ok=0 in seg);
# they are rerun with a blocking stream. Also: allocation cost, and repeats of the 2^28 key sorts.
cd "$(dirname "$0")"
source ~/cudax_bench/cudax_env.sh
OUT=${OUT:-$HOME/cudax_bench/cccl/out}
G=~/cudax_bench/gpurun.sh
mkdir -p $OUT/superseded; mv $OUT/gpu_seg.log $OUT/gpu_fused.log $OUT/gpu_small.log $OUT/superseded/ 2>/dev/null
$G $OUT/gpu_small.log bin/cccl_bench small 7
$G $OUT/gpu_seg.log bin/cccl_bench seg 7
$G $OUT/gpu_fused.log bin/cccl_bench fused 7
$G $OUT/gpu_alloc.log bin/cccl_bench alloc 7
for i in 1 2 3; do
  $G $OUT/gpu_sort28_repeat.log bin/cccl_bench big 28 28 7 k8
  $G $OUT/gpu_sort28_repeat.log bin/cccl_bench_c35 big 28 28 7 k8
done
