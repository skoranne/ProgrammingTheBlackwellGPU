#!/bin/bash
# ab.sh VC MANIFEST_TAG N BIN_A BIN_B: interleaved best-of-3 decode time + token agreement
VC=$1; T=$2; shift 2; NS="$1"; A=$2; B=$3
exec 9>~/mojo_cmp/gpu.lock; flock 9
quiet() { q=0; while [ $q -lt 2 ]; do [ "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" = 0 ] && q=$((q+1)) || q=0; sleep 5; done; }
for n in $NS; do d=/tmp/ct7B_${n}_$T; ba=999; bb=999
  for r in 0 1 2 3; do
    for X in A B; do quiet; bin=$([ $X = A ] && echo $A || echo $B)
      VX_TENSORS=$d/manifest.txt $bin --backend=gpu --fp=fast $VC > /tmp/ab_$X.out 2>&1
      o=$(tail -1 /tmp/ab_$X.out | tr -d '() '); [ $r = 0 ] && continue
      if [ $X = A ]; then ba=$(python3 -c "print(min($ba,$o))"); else bb=$(python3 -c "print(min($bb,$o))"); fi
    done; done
  ta=$(head -n -2 /tmp/ab_A.out | tr -s ' \n' '\n\n' | grep -v '^Running\|^($\|^)$\|^$'); tb=$(head -n -2 /tmp/ab_B.out | tr -s ' \n' '\n\n' | grep -v '^Running\|^($\|^)$\|^$')
  echo "n=$n A=$ba ($(python3 -c "print(round($n/$ba,1))") tok/s) B=$bb ($(python3 -c "print(round($n/$bb,1))") tok/s) tokens: $(cmp <(echo "$ta") <(echo "$tb") 2>&1 | head -1 || true)"
done
