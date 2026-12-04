#!/bin/bash
# run_cpu.sh [parts]: the Arm-CPU baselines (not under the GPU lock; the load average is logged
# with every run because the CPU was shared with other users' jobs). X925 cores = 5-9,15-19.
# With 10 threads, OpenMP / OpenBLAS barriers suffered badly from the co-tenants (spinning
# threads preempted), so every baseline is also run with one thread.
source ~/cudax_bench/cudax_env.sh; cd ~/cudax_bench/sparse
X925="{5},{6},{7},{8},{9},{15},{16},{17},{18},{19}"
log() { echo "### $(date -Is) load $(cat /proc/loadavg) cmd: $*" >> $L; "$@" 2>&1 | tee -a $L; }
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
for part in ${@:-cg pyamg cholmod ba}; do case $part in
cg) L=logs/poisson_cpu.log
  for pass in 1 2; do for g in ${GRIDS:-32 48 64 96 128}; do
    OMP_NUM_THREADS=10 OMP_PROC_BIND=close OMP_PLACES="$X925" log ./poisson_cpu $g 3 10
    log taskset -c 5-9,15-19 ./poisson_cpu $g 3 1
  done; done ;;
pyamg) L=logs/poisson_pyamg.log
  for g in ${GRIDS:-32 48 64 96 128}; do log taskset -c 5-9,15-19 python poisson_pyamg.py $g 3; done ;;
cholmod) L=logs/poisson_cholmod.log
  for g in ${CGRIDS:-32 48 64 96}; do
    log taskset -c 5-9,15-19 ~/.juliaup/bin/julia --project=$HOME/cudax_bench/julia poisson_cholmod.jl $g 3 1
    log taskset -c 5-9,15-19 ~/.juliaup/bin/julia --project=$HOME/cudax_bench/julia poisson_cholmod.jl $g 3 4
  done ;;
ba) L=logs/ba_scipy.log
  for f in ${BAFILES:-ba_6_800.bin ba_16_2000.bin ba_32_5000.bin}; do [ -f $f ] && log taskset -c 5-9,15-19 python ba_scipy.py $f 2; done ;;
esac; done
echo DONE
