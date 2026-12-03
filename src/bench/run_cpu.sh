#!/bin/sh
# run_cpu.sh <max_threads> [thread counts for the scaling kernels]
# prints RESULT lines; 1 thread and <max_threads> for every kernel
MAXT=$1; shift
SWEEP="$*"
for k in triad lower collatz merit sort apsp pi matmul los pdf sar fplan power; do
  for t in 1 $MAXT; do OMP_NUM_THREADS=$t OMP_PROC_BIND=spread ./bin/${k}_cpu; done
done
for t in $SWEEP; do
  for k in triad matmul fplan merit; do OMP_NUM_THREADS=$t OMP_PROC_BIND=spread ./bin/${k}_cpu; done
done
