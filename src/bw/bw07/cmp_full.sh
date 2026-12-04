#!/bin/bash
# cmp_full.sh: the long comparison table. Qwen2.5-7B decode tok/s at 64/256/1024 tokens:
# NESL (stream vs --graph) for Q4 FP64-cache, Q4 PolarQuant, BF16; Ollama Q4_K_M and F16.
# 1 warm-up + R timed runs per cell, interleaved stream/graph; best, median, all times; token check.
BIN=~/nesl-graph/build/aarch64/vx-cpp; VC=~/ozk/qwen_pq4.vc; R=${R:-7}; L=~/ozk/cmp_full.log
P=~/venvs/max/bin/python; M=$(echo ~/.cache/huggingface/hub/models--Qwen--Qwen2.5-7B-Instruct/snapshots/*)
: > $L
# the correctness gate first (it uses the GPU continuously)
while ! tail -1 ~/mojo_cmp/gate_graph.log | grep -q ^runs; do sleep 60; done
for n in 64 256 1024; do for f in "--q4" "--q4 --polar" ""; do d=/tmp/ct7B_${n}_$(echo $f | tr -d " -"); [ -f $d/manifest.txt ] || $P ~/nesl-graph/kbench/llm/prep.py $M $d --ngen $n $f >/dev/null; done; done
exec 9>~/mojo_cmp/gpu.lock; flock 9
quiet() { q=0; while [ $q -lt 3 ]; do [ "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" = 0 ] && q=$((q+1)) || q=0; sleep 10; done; }
stats() { python3 -c "import sys,statistics as s; v=[float(x) for x in sys.argv[2:]]; n=int(sys.argv[1]); print(f\"best {min(v):.3f}s ({n/min(v):.1f} tok/s) median {s.median(v):.3f}s ({n/s.median(v):.1f} tok/s) runs {[round(x,3) for x in v]}\")" "$@"; }
echo "start $(date) R=$R" >> $L
for n in 64 256 1024; do for t in q4 q4polar ""; do
  d=/tmp/ct7B_${n}_$t; A=(); B=(); same=yes
  for r in $(seq 0 $R); do
    quiet; VX_TENSORS=$d/manifest.txt $BIN --backend=gpu --fp=fast $VC > /tmp/cf_A.out 2>&1
    quiet; VX_TENSORS=$d/manifest.txt $BIN --backend=gpu --fp=fast --graph $VC > /tmp/cf_B.out 2>&1
    [ "$(head -n -2 /tmp/cf_A.out)" = "$(head -n -2 /tmp/cf_B.out)" ] || same=NO
    [ $r = 0 ] && continue
    A+=($(tail -1 /tmp/cf_A.out | tr -d "() ")); B+=($(tail -1 /tmp/cf_B.out | tr -d "() "))
  done
  echo "NESL ${t:-bf16} n=$n stream: $(stats $n ${A[@]})" >> $L
  echo "NESL ${t:-bf16} n=$n graph:  $(stats $n ${B[@]}) tokens-same=$same" >> $L
done; done
quiet
cat > /tmp/oll_full.py <<"PY"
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
    v = []
    for i in range(R):
        r = gen(m, n); v.append(r["eval_count"] / (r["eval_duration"] / 1e9))
    print(f"Ollama {m} n={n} eval_count={r[eval_count]} best {max(v):.1f} tok/s median {statistics.median(v):.1f} tok/s runs {[round(x,1) for x in v]}", flush=True)
gen(m, 1, keep=0)
PY
python3 /tmp/oll_full.py qwen2.5:7b-instruct $R 64 256 1024 >> $L 2>&1
python3 /tmp/oll_full.py qwen2.5:7b-instruct-fp16 $R 64 256 1024 >> $L 2>&1
echo "done $(date)" >> $L
