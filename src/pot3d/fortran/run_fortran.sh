#!/bin/bash
# run_fortran.sh VARIANT CASE [NRANKS] -- run upstream POT3D (built by build_fortran.sh) on a
# validation case from ../cases.sh in ~/pot3d_runs/<VARIANT>_<CASE>_np<NRANKS>/ and print one
# summary line:
#   fortran VARIANT CASE np=N iters=.. resid=.. Wr=.. Wt=.. Wp=.. W=.. potfld_s=.. wall_s=.. gpu_util=..
# potfld_s is POT3D's own "Time used in POTFLD" (matrix load + PCG solve); wall_s is the process.
set -e
V=$1; C=$2; NPR=${3:-1}
HERE=$(cd "$(dirname "$0")" && pwd)
BIN=${BIN:-$HOME/pot3d_bin}
D=$HOME/pot3d_runs/${V}_${C}_np${NPR}
rm -rf "$D"; "$HERE/../cases.sh" write "$C" "$D"; cd "$D"
case $V in
  nv-*) NVROOT=$( [ "$(uname -m)" = aarch64 ] && echo /opt/nvidia/hpc_sdk/Linux_aarch64/26.1 || echo /opt/nvidia/hpc_sdk/Linux_x86_64/25.1 )
        # HPC-X Open MPI must be told where it lives, and a singleton (no mpirun) hangs in MPI_Init.
        export OPAL_PREFIX=$(ls -d $NVROOT/comm_libs/*/hpcx/hpcx-*/ompi | head -1)
        M="$OPAL_PREFIX/bin/mpirun" ;;
  *) M=mpirun ;;
esac
util=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits 2>/dev/null | head -1 || true)
t0=$(date +%s.%N)
if [ "$NPR" = 1 ] && [ "$M" = mpirun ]; then "$BIN/pot3d_$V" > stdout.txt 2>&1
else $M --oversubscribe -np "$NPR" "$BIN/pot3d_$V" > stdout.txt 2>&1; fi
t1=$(date +%s.%N)
util2=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits 2>/dev/null | head -1 || true)
it=$(awk '/Number of iterations =/{print $NF}' pot3d.out)
res=$(awk '/CG solver has converged/{getline; print $NF}' pot3d.out)
e() { awk -v k="$1" 'index($0,k)==1{print $NF}' pot3d.out; }
pf=$(awk '/Time used in POTFLD/{print $NF; exit}' timing.out)
printf 'fortran %s %s np=%s iters=%s resid=%s Wr=%s Wt=%s Wp=%s W=%s potfld_s=%s wall_s=%.3f gpu_util=%s/%s\n' \
  "$V" "$C" "$NPR" "$it" "$res" "$(e 'Energy in Br')" "$(e 'Energy in Bt')" "$(e 'Energy in Bp')" \
  "$(e 'Magnetic energy')" "$pf" "$(echo "$t1 - $t0" | bc)" "${util:-na}" "${util2:-na}"
