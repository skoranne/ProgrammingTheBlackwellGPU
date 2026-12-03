#!/bin/sh
# bw05_rounds.sh <round> : one round of the bw05 comparisons on the shared GB10.
# The book's CUDA programs (../bin121, ../gold/bin, built from src/bench and
# src/gold) and the cuTile programs run one after the other, so that both see
# the same load; the chapter reports the fastest of three rounds.
r=${1:-1}
o=rounds/r$r.txt
mkdir -p rounds
{
  echo "# round $r $(date -Iseconds)"
  nvidia-smi --query-compute-apps=pid,process_name,used_memory --format=csv,noheader | sed 's/^/# app: /'
  ../bin121/triad_gpu | grep "kernel=triad"
  python bw05_triad.py 25 256,1024,4096 | grep RESULT
  ../bin121/pi_gpu 2>/dev/null
  python bw05_pi.py 29 | grep RESULT
  ../bin121/matmul_gpu 1536
  ../bin121/matmul_gpu 4096
  python bw05_matmul.py 1536,4096 fp16,bf16,tf32,fp32 | grep -E "RESULT|FAIL"
  python bw05_matmul.py 8192 fp16 | grep -E "RESULT|FAIL"
  ../gold/bin/gold_opt 10 3
  python bw05_gold.py 10 32,64,128 3 4 | grep RESULT
  python bw05_gold.py 9 64 3 4 | grep RESULT
  ../gold/bin/gold_opt 9 3
} > $o 2>&1
echo "round $r done"
