#!/bin/bash
# run_vx.sh LABEL CASE CMD... -- run pot3d VCODE for CASE (vc/pot3d_CASE.vc) with the runtime command
# CMD (the .vc path is appended), keep stdout in results/raw/, and print the vx_summary.py lines
# (compared against the Fortran run ~/pot3d_runs/{gnu,nv-cpu}_CASE_np1 when it exists) plus the process
# wall time and the GPU utilisation before/after (nvidia-smi; "na" without an NVIDIA GPU).
HERE=$(cd "$(dirname "$0")" && pwd)
L=$1; C=$2; shift 2
RAW=$HERE/results/raw; mkdir -p "$RAW"
O=$RAW/${HOSTTAG:-$(hostname -s)}_${L}_${C}.txt
u0=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits 2>/dev/null | head -1)
t0=$(python3 -c 'import time;print(time.time())')
"$@" "$HERE/vc/pot3d_$C.vc" > "$O" 2>&1
rc=$?
t1=$(python3 -c 'import time;print(time.time())')
u1=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits 2>/dev/null | head -1)
F=
for d in gnu_${C}_np1 nv-cpu_${C}_np1 nv-cpu_${C}_np8; do
  [ -z "$F" ] && [ -f "$HOME/pot3d_runs/$d/pot3d.out" ] && F=$HOME/pot3d_runs/$d
done
python3 "$HERE/vx_summary.py" "$L" "$C" "$O" $F || { echo "FAILED rc=$rc: $L $C (see $O)"; tail -5 "$O"; }
echo "wall $L $C wall_s=$(python3 -c "print(round($t1-$t0,3))") gpu_util=${u0:-na}/${u1:-na} host=${HOSTTAG:-$(hostname -s)}"
