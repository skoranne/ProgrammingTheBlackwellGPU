X=~/nesl-attn/build/aarch64/vx-cpp; cd ~/ozk
mk() { d=/tmp/pz7B_${1}_$2; rm -rf $d; mkdir $d; python3 -c "
import struct
w=list(struct.unpack('<13i',open('/tmp/pq7B64/cfg.i32','rb').read())); w[8]=$1; w.append($2)
open('$d/cfg.i32','wb').write(struct.pack('<14i',*w))"; sed -e "s#/tmp/pq7B64/cfg.i32 0 13#$d/cfg.i32 0 14#" /tmp/pq7B64/manifest.txt > $d/manifest.txt; }
for n in 64 256 1024; do for p in 0 1; do mk $n $p; for r in 1 2; do
  VX_TENSORS=/tmp/pz7B_${n}_$p/manifest.txt flock ~/mojo_cmp/gpu.lock $X --backend=gpu --fp=fast qwen_pq.vc > /tmp/pzb_${n}_$p.out 2>&1
  echo "n=$n polar=$p run=$r $(tail -2 /tmp/pzb_${n}_$p.out | tr -d '()\n')"; done; done
  echo "n=$n tokens differ at: $(cmp <(head -n -2 /tmp/pzb_${n}_0.out | tr ' ' '\n') <(head -n -2 /tmp/pzb_${n}_1.out | tr ' ' '\n') 2>&1 | head -1)"; done
for tb in 6 4 3; do VX_PQ_TBITS=$tb VX_TENSORS=/tmp/pz7B_256_1/manifest.txt flock ~/mojo_cmp/gpu.lock $X --backend=gpu --fp=fast qwen_pq.vc > /tmp/pzt$tb.out 2>&1
  echo "tbits=$tb 256: $(cmp <(head -n -2 /tmp/pzb_256_0.out | tr ' ' '\n') <(head -n -2 /tmp/pzt$tb.out | tr ' ' '\n') 2>&1 | head -1)"; done
