#!/bin/bash
# abg.sh VC TAG "NS" BIN "FLAGS_B" [ENV_B]: interleaved best-of-3 decode, A = BIN, B = BIN FLAGS_B (env ENV_B), token check
VC=$1; T=$2; NS="$3"; BIN=$4; FB="$5"; EB="$6"
exec 9>~/mojo_cmp/gpu.lock; flock 9
quiet() { q=0; while [ $q -lt 2 ]; do [ "$(nvidia-smi --query-compute-apps=pid --format=csv,noheader | wc -l)" = 0 ] && q=$((q+1)) || q=0; sleep 3; done; }
for n in $NS; do d=/tmp/ct7B_${n}_$T; ba=999; bb=999
  for r in 0 1 2 3; do
    for X in A B; do quiet
      if [ $X = A ]; then VX_TENSORS=$d/manifest.txt $BIN --backend=gpu --fp=fast $VC > /tmp/abg_A.out 2>&1
      else env $EB VX_TENSORS=$d/manifest.txt $BIN --backend=gpu --fp=fast $FB $VC > /tmp/abg_B.out 2>&1; fi
      o=$(grep -v "^vx graph" /tmp/abg_$X.out | tail -1 | tr -d "() "); [ $r = 0 ] && continue
      if [ $X = A ]; then ba=$(python3 -c "print(min($ba,$o))"); else bb=$(python3 -c "print(min($bb,$o))"); fi
    done; done
  ta=$(grep -v "^vx graph" /tmp/abg_A.out | head -n -2); tb=$(grep -v "^vx graph" /tmp/abg_B.out | head -n -2)
  echo "$T n=$n A=$ba ($(python3 -c "print(round($n/$ba,1))") tok/s) B=$bb ($(python3 -c "print(round($n/$bb,1))") tok/s) $( [ "$ta" = "$tb" ] && echo tokens-same || echo TOKENS-DIFFER)"
done
