#!/bin/bash
# cmp_table.sh BIN VC TAG: NESL 7B (Q4 fp64/polar, BF16) at 64/256/1024 + Ollama Q4_K_M / F16, on a quiet GPU
BIN=${1:-~/nesl-attn2/build/aarch64/vx-cpp}; VC=${2:-~/ozk/qwen_pq4.vc}; TAG=${3:-head}
P=~/venvs/max/bin/python; L=~/ozk/cmp_$TAG.log; : > $L
M=$(echo ~/.cache/huggingface/hub/models--Qwen--Qwen2.5-7B-Instruct/snapshots/*)
for n in 64 256 1024; do for f in "--q4" "--q4 --polar" ""; do d=/tmp/ct7B_${n}_$(echo $f | tr -d ' -'); [ -f $d/manifest.txt ] || $P ~/nesl-attn2/kbench/llm/prep.py $M $d --ngen $n $f >/dev/null; done; done
exec 9>~/mojo_cmp/gpu.lock; flock 9
quiet() { q=0; while [ $q -lt 2 ]; do [ "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" = 0 ] && q=$((q+1)) || q=0; sleep 10; done; }
quiet; echo "start $(date)" >> $L
for n in 64 256 1024; do for f in q4 q4polar ""; do
  [ -z "$f" ] && [ $n = 1024 ] && continue
  d=/tmp/ct7B_${n}_$f; best=999
  for r in 0 1 2 3; do quiet; o=$(VX_TENSORS=$d/manifest.txt $BIN --backend=gpu --fp=fast $VC 2>&1 | tail -1 | tr -d '() '); [ $r = 0 ] && continue
    best=$(python3 -c "print(min($best,$o))"); done
  echo "NESL ${f:-bf16} n=$n decode_s=$best tok/s=$(python3 -c "print(round($n/$best,1))")" >> $L
done; done
quiet
cat > /tmp/oll_n.py <<'PY'
import json, sys, urllib.request
URL = "http://127.0.0.1:11434/api/generate"
P = ("<|im_start|>system\nYou are Qwen, created by Alibaba Cloud. You are a helpful assistant.<|im_end|>\n"
     "<|im_start|>user\nExplain how a CPU cache works, in detail.<|im_end|>\n<|im_start|>assistant\n")
def gen(model, n, keep="5m"):
    body = json.dumps({"model": model, "prompt": P, "stream": False, "raw": True, "keep_alive": keep,
                       "options": {"temperature": 0, "top_k": 1, "seed": 1, "num_predict": n, "num_ctx": 4096}}).encode()
    return json.load(urllib.request.urlopen(urllib.request.Request(URL, body, {"Content-Type": "application/json"}), timeout=1800))
m = sys.argv[1]; gen(m, 8)
for n in map(int, sys.argv[2:]):
    bt = 0.0
    for i in range(3):
        r = gen(m, n); bt = max(bt, r["eval_count"] / (r["eval_duration"] / 1e9))
    print(f"Ollama {m} n={n} eval_count={r['eval_count']} tok/s={bt:.1f}", flush=True)
gen(m, 1, keep=0)
PY
python3 /tmp/oll_n.py qwen2.5:7b-instruct 64 256 1024 >> $L 2>&1
python3 /tmp/oll_n.py qwen2.5:7b-instruct-fp16 64 256 >> $L 2>&1
echo "done $(date)" >> $L
