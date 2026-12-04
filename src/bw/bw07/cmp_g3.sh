#!/bin/bash
# cmp_g3.sh: after cmp_tail.sh: rebuild with the capture-safe upring fix, rerun graph vs stream at 1024
L=~/ozk/cmp_g3.log; R=${R:-7}; : > $L
while ! grep -q "^done" ~/ozk/cmp_tail.log; do sleep 30; done
rm -rf ~/nesl-graph3; cp -a ~/nesl-graph2 ~/nesl-graph3; cp ~/ozk/kernels_cuda.g3.cu ~/nesl-graph3/rt-cpp/kernels_cuda.cu
(cd ~/nesl-graph3 && make cpp) > ~/ozk/g3_build.log 2>&1 || { echo "build failed" >> $L; echo done >> $L; exit; }
exec 9>~/mojo_cmp/gpu.lock; flock 9
quiet() { q=0; while [ $q -lt 3 ]; do [ "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" = 0 ] && q=$((q+1)) || q=0; sleep 10; done; }
stats() { python3 -c "import sys,statistics as s; v=[float(x) for x in sys.argv[2:]]; n=int(sys.argv[1]); print(f\"best {min(v):.3f}s ({n/min(v):.1f} tok/s) median {s.median(v):.3f}s ({n/s.median(v):.1f} tok/s) runs {[round(x,3) for x in v]}\")" "$@"; }
echo "start $(date) R=$R" >> $L
BIN=~/nesl-graph3/build/aarch64/vx-cpp; VC=~/ozk/qwen_pq4.vc
for t in q4 q4polar ""; do n=1024
  d=/tmp/ct7B_${n}_$t; A=(); B=(); same=yes
  for r in $(seq 0 $R); do
    quiet; VX_TENSORS=$d/manifest.txt $BIN --backend=gpu --fp=fast $VC > /tmp/g3_A.out 2>&1
    quiet; VX_TENSORS=$d/manifest.txt $BIN --backend=gpu --fp=fast --graph $VC > /tmp/g3_B.out 2>&1
    [ "$(head -n -2 /tmp/g3_A.out)" = "$(head -n -2 /tmp/g3_B.out)" ] || { same=NO; diff <(head -n -2 /tmp/g3_A.out) <(head -n -2 /tmp/g3_B.out) | head -6 >> $L; }
    [ $r = 0 ] && { grep -i "graph\|upring" /tmp/g3_B.out | head -5 >> $L; continue; }
    A+=($(tail -1 /tmp/g3_A.out | tr -d "() ")); B+=($(tail -1 /tmp/g3_B.out | tr -d "() "))
  done
  echo "NESL ${t:-bf16} n=$n stream(g3): $(stats $n ${A[@]})" >> $L
  echo "NESL ${t:-bf16} n=$n graph(g3):  $(stats $n ${B[@]}) tokens-same=$same" >> $L
done
echo "done $(date)" >> $L
