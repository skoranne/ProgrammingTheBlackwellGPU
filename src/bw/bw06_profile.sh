#!/bin/sh
# bw06_profile.sh : Nsight Compute profiles of the GEMM steps on the GB10 (n=4096).
# Full section reports for an intermediate and the best kernel of each family,
# and a short metric list (time, DRAM and L2 bytes, FLOP counters) for every
# kernel, from which the roofline points are computed.
NCU=/usr/local/cuda/bin/ncu
SECT="--section SpeedOfLight --section LaunchStats --section Occupancy \
 --section ComputeWorkloadAnalysis --section MemoryWorkloadAnalysis \
 --section WarpStateStats --section InstructionStats --section SchedulerStats"
N=4096
[ -n "$METRICS_ONLY" ] || {
prof() {  # name kernel-arg kernel-regex
  $NCU $SECT --launch-skip 1 --launch-count 1 -k "regex:$3" ./bw06_gemm $2 $N 1 \
    > ncu_$1.txt 2>&1
}
prof reg     reg      sg1_regblock
prof vec     vec      sg2_vec
prof cpasync cpasync  sg3_cpasync
prof cp_f16  cp_f16   mma_cpasync
prof tma_f16 tma_f16  mma_tma
prof swz_f16 swz_f16  mma_tma
prof swz_fp8 swz_fp8  mma_tma
}
# dram__bytes_* report n/a on the GB10; L2 misses (32-byte sectors) stand in for DRAM traffic.
# --clock-control none: the durations are taken at the clocks the GPU runs at,
# not at the base clock to which ncu locks the SMs by default (978 MHz here).
MET=gpu__time_duration.sum,lts__t_bytes.sum,lts__t_sectors_lookup_miss.sum,sm__throughput.avg.pct_of_peak_sustained_elapsed,gpu__compute_memory_throughput.avg.pct_of_peak_sustained_elapsed
: > ncu_metrics.txt
for kr in naive:sg0_naive tiled:sg0_tiled reg:sg1_regblock vec:sg2_vec cpasync:sg3_cpasync \
          cpswz:sg3_cpasync cp_f16:mma_cpasync tma_f16:mma_tma swz_f16:mma_tma \
          cp_fp8:mma_cpasync tma_fp8:mma_tma swz_fp8:mma_tma; do
  k=${kr%%:*}; r=${kr#*:}
  echo "== $k" >> ncu_metrics.txt
  $NCU --clock-control none --metrics $MET --launch-skip 1 --launch-count 1 -k "regex:$r" ./bw06_gemm $k $N 1 \
    2>&1 | grep -E "TFLOP|gpu__|dram__|lts__|sm__" >> ncu_metrics.txt
done
