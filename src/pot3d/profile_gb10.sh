#!/bin/bash
# profile_gb10.sh [CASE] -- profiling data for RESULTS.md "Optimisation opportunities" (GB10 host).
#  1. per-PCG-iteration kernel / fused-kernel / transfer counts from vx-cpp --emit-stats: the
#     program is run at epscg=1e-9 and at a looser epscg (sed on the one CONST FLOAT 1.0e-9), and
#     the difference of the counters is divided by the difference of the iteration counts
#     (so the one-off set-up cancels);
#  2. VX_PROF=1: per-opcode synchronous time and the hottest fused programs;
#  3. nsys profile --stats=true of the NESL GPU run and of upstream POT3D (nvfortran stdpar).
# Output: results/profile_<case>/
HERE=$(cd "$(dirname "$0")" && pwd)
C=${1:-small}; B=$HERE/../../build/aarch64/vx-cpp
O=$HERE/results/profile_$C; mkdir -p "$O"
VC=$HERE/vc/pot3d_$C.vc
sed 's/^CONST FLOAT 1.0e-9$/CONST FLOAT 1.0e-4/' "$VC" > "$O/pot3d_${C}_eps4.vc"
for mode in "cpu:--threads=8 --dag=0" "cuda:--backend=cuda --dag=0" "cuda-dag:--backend=cuda"; do
  tag=${mode%%:*}; opts=${mode#*:}
  "$B" $opts --emit-stats "$VC" > "$O/stats_${tag}_full.txt" 2>&1
  "$B" $opts --emit-stats "$O/pot3d_${C}_eps4.vc" > "$O/stats_${tag}_eps4.txt" 2>&1
  python3 - "$O/stats_${tag}_full.txt" "$O/stats_${tag}_eps4.txt" "$tag" <<'EOF' | tee -a "$O/per_iteration.txt"
import json, re, sys
def rd(p):
    s = open(p).read()
    it = int(re.search(r"\(\s*(\d+)\s*\)", s.split("Exiting..")[1]).group(1))
    st = json.loads([l for l in s.splitlines() if l.startswith('{"backend"')][0])
    return it, st
(i1, a), (i2, b) = rd(sys.argv[1]), rd(sys.argv[2])
d = {k: (a[k] - b[k]) / (i1 - i2) for k in a if isinstance(a[k], (int, float)) and k in b}
print(sys.argv[3], f"iters {i1} vs {i2}:", " ".join(f"{k}={v:.2f}" for k, v in d.items() if v))
EOF
done
VX_PROF=1 "$B" --backend=cuda --dag=0 "$VC" 2>&1 | grep -v '^(' > "$O/vx_prof_cuda.txt"
VX_PROF=1 "$B" --threads=8 --dag=0 "$VC" 2>&1 | grep -v '^(' > "$O/vx_prof_cpu.txt"
if command -v nsys >/dev/null; then
  nsys profile --stats=true -t cuda -o "$O/nsys_vxcpp" --force-overwrite=true \
    "$B" --backend=cuda --dag=0 "$VC" > "$O/nsys_vxcpp_stats.txt" 2>&1
  D=$HOME/pot3d_runs/nsys_nvgpu_$C; rm -rf "$D"; "$HERE/cases.sh" write "$C" "$D"
  OPAL_PREFIX=$(ls -d /opt/nvidia/hpc_sdk/Linux_aarch64/26.1/comm_libs/*/hpcx/hpcx-*/ompi | head -1)
  (cd "$D" && OPAL_PREFIX=$OPAL_PREFIX nsys profile --stats=true -t cuda,openacc,openmp \
     -o "$O/nsys_fortran_nvgpu" --force-overwrite=true "$OPAL_PREFIX/bin/mpirun" -np 1 \
     "$HOME/pot3d_bin/pot3d_nv-gpu" > "$O/nsys_fortran_nvgpu_stats.txt" 2>&1)
fi
nvidia-smi --query-gpu=utilization.gpu --format=csv > "$O/gpu_util_after.txt"
echo "profile written to $O"
