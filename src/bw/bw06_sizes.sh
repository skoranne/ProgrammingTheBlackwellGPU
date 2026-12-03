#!/bin/sh
# bw06_sizes.sh : rate against n for the TMA kernels with and without grouped
# tile order, FP16 and FP8, and the cuBLAS references (where does the L2 cliff fall?).
OUT=${OUT:-bw06_sizes.txt}
: > "$OUT"
for r in 1 2; do
  echo "# round $r $(date -Is)" >> "$OUT"
  nvidia-smi --query-compute-apps=pid,process_name,used_memory --format=csv | sed 's/^/# /' >> "$OUT"
  for n in 1024 1536 2048 2560 3072 3584 4096 4608 5120 5632 6144 7168 8192; do
    for k in tma_f16 swz_f16 cublas_h tma_fp8 swz_fp8 cublaslt_fp8; do
      timeout 60 ./bw06_gemm $k $n 5 >> "$OUT" 2>&1 || echo "$k $n FAILED" >> "$OUT"
    done
  done
done
