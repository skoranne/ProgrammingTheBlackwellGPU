#!/bin/bash
# run_cpu.sh <tag> [eig_max]: the NVPL baselines on the Arm cores, with the load average before and after each run
# (the CPU of spark-bc08 is shared and cannot be locked).
source ~/cudax_bench/cudax_env.sh; cd ~/cudax_bench/dense; tag=${1:-a}; emax=${2:-4096}
for cfg in "10 active" "20 passive"; do
  set -- $cfg; T=$1; P=$2
  for what in gemm solve; do
    out=cpu_${what}_T${T}_${tag}.txt
    { echo "# $(date -Is) load before: $(cat /proc/loadavg) OMP_NUM_THREADS=$T OMP_WAIT_POLICY=$P"
      OMP_NUM_THREADS=$T OMP_WAIT_POLICY=$P timeout 1800 ./nvpl_dense 5 $emax $what
      echo "# $(date -Is) load after: $(cat /proc/loadavg) exit $?"; } > $out 2>&1
  done
  { echo "# $(date -Is) load before: $(cat /proc/loadavg) threads $T OMP_WAIT_POLICY=$P"
    OMP_WAIT_POLICY=$P timeout 900 ./nvpl_tensor_bench 5 $T
    echo "# $(date -Is) load after: $(cat /proc/loadavg)"; } > cpu_tensor_T${T}_${tag}.txt 2>&1
done
