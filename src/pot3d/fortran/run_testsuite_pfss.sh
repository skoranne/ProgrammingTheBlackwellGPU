#!/bin/bash
# run_testsuite_pfss.sh [NRANKS] -- upstream testsuite case potential_field_source_surface
# (55x181x361, HMI magnetogram from HDF5) with the gfortran+HDF5 build, compared with the
# reference output shipped in the testsuite (iterations and magnetic energies).
set -e
NPR=${1:-8}; SRC=${POT3D_ROOT:-$HOME/pot3d_src}
T=$SRC/testsuite/potential_field_source_surface
D=$HOME/pot3d_runs/testsuite_pfss_np$NPR; rm -rf "$D"; mkdir -p "$D"; cp "$T"/input/* "$D/"
cd "$D"
t0=$(date +%s.%N); mpirun --oversubscribe -np "$NPR" "$HOME/pot3d_bin/pot3d_gnu-h5" > stdout.txt 2>&1; t1=$(date +%s.%N)
for f in pot3d.out "$T/reference/pot3d.out"; do
  echo "$(basename "$(dirname "$f")")/$(basename "$f"): iters=$(awk '/Number of iterations =/{print $NF}' "$f") $(grep -E '^(Energy|Magnetic)' "$f" | awk '{printf "%s=%s ", $3, $NF}')"
done
echo "POTFLD_s=$(awk '/Time used in POTFLD/{print $NF; exit}' timing.out) wall_s=$(echo "$t1 - $t0" | bc) np=$NPR"
