#!/bin/bash
# cmp_tail.sh: after cmp_full.sh: graph at 1024 with the upload-ring fix, the Q4 GEMV v2 branch, Ollama (fixed).
L=~/ozk/cmp_tail.log; R=${R:-7}; : > $L
while ! grep -q "^done" ~/ozk/cmp_full.log; do sleep 30; done
exec 9>~/mojo_cmp/gpu.lock; flock 9
quiet() { q=0; while [ $q -lt 3 ]; do [ "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" = 0 ] && q=$((q+1)) || q=0; sleep 10; done; }
stats() { python3 -c "import sys,statistics as s; v=[float(x) for x in sys.argv[2:]]; n=int(sys.argv[1]); print(f\"best {min(v):.3f}s ({n/min(v):.1f} tok/s) median {s.median(v):.3f}s ({n/s.median(v):.1f} tok/s) runs {[round(x,3) for x in v]}\")" "$@"; }
echo "start $(date) R=$R" >> $L
BIN=~/nesl-graph2/build/aarch64/vx-cpp; VC=~/ozk/qwen_pq4.vc
for n in 1024 256 64; do for t in q4 q4polar ""; do
  [ $n != 1024 ] && [ -z "$t" ] && continue
  d=/tmp/ct7B_${n}_$t; A=(); B=(); same=yes
  for r in $(seq 0 $R); do
    quiet; VX_TENSORS=$d/manifest.txt $BIN --backend=gpu --fp=fast $VC > /tmp/ct_A.out 2>&1
    quiet; VX_TENSORS=$d/manifest.txt $BIN --backend=gpu --fp=fast --graph $VC > /tmp/ct_B.out 2>&1
    [ "$(head -n -2 /tmp/ct_A.out)" = "$(head -n -2 /tmp/ct_B.out)" ] || { same=NO; tail -2 /tmp/ct_B.out >> $L; }
    [ $r = 0 ] && continue
    A+=($(tail -1 /tmp/ct_A.out | tr -d "() ")); B+=($(tail -1 /tmp/ct_B.out | tr -d "() "))
  done
  echo "NESL ${t:-bf16} n=$n stream(fix): $(stats $n ${A[@]})" >> $L
  echo "NESL ${t:-bf16} n=$n graph(fix):  $(stats $n ${B[@]}) tokens-same=$same" >> $L
done; done
# the Q4 GEMV v2 branch (FP64 KV cache program of that branch)
Q=~/nesl-q4/build/aarch64/vx-cpp; QV=~/nesl-q4/kbench/vc/qwen.vc
for n in 64 256 1024; do d=/tmp/ct7B_${n}_q4; A=()
  for r in $(seq 0 $R); do quiet; VX_TENSORS=$d/manifest.txt $Q --backend=gpu --fp=fast $QV > /tmp/ct_Q.out 2>&1
    [ $r = 0 ] && { [ "$(head -n -2 /tmp/ct_Q.out)" = "$(head -n -2 /tmp/ct_A.out 2>/dev/null)" ] && echo "q4v2 n=$n first-run tokens = graph2 q4? (only meaningful at n=64)" >> $L; tail -3 /tmp/ct_Q.out >> $L; continue; }
    A+=($(tail -1 /tmp/ct_Q.out | tr -d "() ")); done
  echo "NESL q4-gemv-v2 branch n=$n: $(stats $n ${A[@]})" >> $L
done
quiet
cat > /tmp/oll_tail.py <<"PY"
import json, sys, statistics, urllib.request
URL = "http://127.0.0.1:11434/api/generate"
P = ("<|im_start|>system\nYou are Qwen, created by Alibaba Cloud. You are a helpful assistant.<|im_end|>\n"
     "<|im_start|>user\nExplain how a CPU cache works, in detail.<|im_end|>\n<|im_start|>assistant\n")
def gen(model, n, keep="5m"):
    body = json.dumps({"model": model, "prompt": P, "stream": False, "raw": True, "keep_alive": keep,
                       "options": {"temperature": 0, "top_k": 1, "seed": 1, "num_predict": n, "num_ctx": 4096}}).encode()
    return json.load(urllib.request.urlopen(urllib.request.Request(URL, body, {"Content-Type": "application/json"}), timeout=3600))
m = sys.argv[1]; R = int(sys.argv[2]); gen(m, 8)
for n in map(int, sys.argv[3:]):
    v = []; pf = []
    for i in range(R):
        r = gen(m, n); v.append(r["eval_count"] / (r["eval_duration"] / 1e9))
        pf.append(r["prompt_eval_count"] / (r["prompt_eval_duration"] / 1e9))
    print(f"Ollama {m} n={n} eval_count={r['eval_count']} best {max(v):.1f} tok/s median {statistics.median(v):.1f} tok/s runs {[round(x,1) for x in v]} prefill-median {statistics.median(pf):.0f}", flush=True)
gen(m, 1, keep=0)
PY
python3 /tmp/oll_tail.py qwen2.5:7b-instruct $R 64 256 1024 >> $L 2>&1
python3 /tmp/oll_tail.py qwen2.5:7b-instruct-fp16 $R 64 256 1024 >> $L 2>&1
echo "done $(date)" >> $L
