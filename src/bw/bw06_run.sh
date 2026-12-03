#!/bin/sh
# bw06_run.sh : build and run the GEMM progression on the GB10 (spark-bc08).
# Each kernel/size is a separate process (under one minute each); the sweep
# is repeated ROUNDS times and the GPU's other tenants are recorded each round.
set -e
NVCC=/usr/local/cuda/bin/nvcc
$NVCC -O3 -std=c++17 -arch=sm_121a -lineinfo bw06_gemm.cu -o bw06_gemm \
      -lcublas -lcublasLt -lcuda
ROUNDS=${ROUNDS:-2}
OUT=${OUT:-bw06_results.txt}
: > "$OUT"
for r in $(seq 1 "$ROUNDS"); do
  echo "# round $r $(date -Is)" >> "$OUT"
  nvidia-smi --query-compute-apps=pid,process_name,used_memory --format=csv \
    | sed 's/^/# /' >> "$OUT"
  nvidia-smi --query-gpu=clocks.sm,clocks.max.sm,temperature.gpu,power.draw,utilization.gpu \
    --format=csv | sed 's/^/# /' >> "$OUT"
  for n in 2048 4096 8192; do
    for k in naive tiled reg vec cpasync cpswz cublas_s \
             cp_f16 tma_f16 cl_f16 swz_f16 cublas_h \
             cp_bf16 tma_bf16 swz_bf16 cublas_bf \
             cp_fp8 tma_fp8 swz_fp8 cublaslt_fp8; do
      timeout 60 ./bw06_gemm $k $n 5 >> "$OUT" 2>&1 || echo "$k $n FAILED" >> "$OUT"
    done
  done
done
# the multicast variant is run apart: on sm_121a every multicast TMA load is a
# driver "syscall" taking tens of milliseconds (see bw06_mcprobe.cu)
if [ -n "$MC" ]; then
  $NVCC -O3 -std=c++17 -arch=sm_121a bw06_mcprobe.cu -o bw06_mcprobe -lcublas -lcuda
  ./bw06_mcprobe >> "$OUT" 2>&1
  for n in 256 512 1024; do
    for k in tma_f16 cl_f16 mc_f16; do timeout 60 ./bw06_gemm $k $n 3 >> "$OUT" 2>&1; done
  done
fi
