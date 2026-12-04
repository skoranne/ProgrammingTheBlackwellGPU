#!/bin/bash
# bench_all.sh ROUNDS "CASES" "IMPLS" -- interleaved benchmark rounds of every implementation.
# Every result line is appended to results/bench_<host>.txt (the RESULTS.md tables report the
# fastest round per implementation/case and the GPU utilisation recorded with it).
#   IMPLS (space separated), each run once per round and case:
#     f-gnu f-gnu8 f-nvgpu f-nvcpu        upstream POT3D (fortran/run_fortran.sh; gnu8 = 8 MPI ranks)
#     f-gnuomp                            gfortran -fopenmp, 1 rank x $T OpenMP threads
#     jl-cpu jl-cuda                      pot3d.jl, 8 threads / CUDA.jl (best of 2 reps in-process)
#     vx-cpu vx-cuda                      pot3d.vc on vx-cpp --dag=0 (8 threads / --backend=cuda)
#     vx-cpu-dag vx-cuda-dag              same with the default whole-DAG fusion (small only: memory)
#     vx-cpu-blk vx-cuda-blk              same as vx-cpu-dag / vx-cuda-dag with --fp=blocked (chunked FLOAT folds)
#     vx-metal                            pot3d.vc on vx-cpp --backend=metal (macOS)
#     mojo-cpu mojo-gpu                   mojo/pot3d.mojo: $T CPU tasks / GPU (best of 2 reps in-process;
#                                         needs the Bazel build, mojo/pot3d_mojo.sh --build)
#     vxf-cpu vxf-gpu vxjl-cpu vxjl-cuda  pot3d.vc on vx-fortran (gfortran OpenMP / nvfortran stdpar)
#                                         and vx-julia (8 threads / CUDA.jl)
# Env: JULIA (default ~/.juliaup/bin/julia), THREADS (default 8).
HERE=$(cd "$(dirname "$0")" && pwd)
R=${1:-3}; CASES=${2:-"small medium"}; IMPLS=${3:-"f-gnu vx-cpu"}
A=$(uname -m); B=$HERE/../../build/$A
JL=${JULIA:-$HOME/.juliaup/bin/julia}; T=${THREADS:-8}
OUTF=$HERE/results/bench_${HOSTTAG:-$(hostname -s)}.txt; mkdir -p "$HERE/results"
util() { nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits 2>/dev/null | head -1; }
fref() { for d in gnu_$1_np1 nv-cpu_$1_np1 nv-cpu_$1_np$T; do
  [ -f "$HOME/pot3d_runs/$d/pot3d.out" ] && { echo "--fref $HOME/pot3d_runs/$d"; return; }; done; }
run1() {   # impl case
  local c=$2
  case $1 in
    f-gnu)   "$HERE/fortran/run_fortran.sh" gnu "$c" 1 ;;
    f-gnu8)  "$HERE/fortran/run_fortran.sh" gnu "$c" "$T" ;;
    f-nvgpu) "$HERE/fortran/run_fortran.sh" nv-gpu "$c" 1 ;;
    f-nvcpu) "$HERE/fortran/run_fortran.sh" nv-cpu "$c" "$T" ;;
    f-gnuomp) OMP_NUM_THREADS=$T "$HERE/fortran/run_fortran.sh" gnu-omp "$c" 1 ;;
    f-nvcpu1) "$HERE/fortran/run_fortran.sh" nv-cpu "$c" 1 ;;
    jl-cpu)  FR=$(fref "$c")
             echo "$("$JL" -t "$T" "$HERE/pot3d.jl" "$c" --reps 2 $FR 2>&1 | grep -E '^(julia|compare)' | tr '\n' ' ') pre_util=$(util)" ;;
    jl-cuda) FR=$(fref "$c")
             echo "$("$JL" "$HERE/pot3d.jl" "$c" --gpu --reps 2 $FR 2>&1 | grep -E '^(julia|compare)' | tr '\n' ' ')" ;;
    # --dag=0: with whole-DAG fusion on, the never-read PCG iterate x (x += alpha*p) stays lazy
    # across the tail recursion and retains every p (3.4 GB RSS at "small", K600 OOM); see RESULTS.md
    vx-cpu)  "$HERE/run_vx.sh" vx-cpp-cpu "$c" "$B/vx-cpp" --threads="$T" --dag=0 --emit-stats ;;
    vx-cuda) "$HERE/run_vx.sh" vx-cpp-cuda "$c" "$B/vx-cpp" --backend=cuda --dag=0 --emit-stats ;;
    vx-cpu-dag)  "$HERE/run_vx.sh" vx-cpp-cpu-dag "$c" "$B/vx-cpp" --threads="$T" --emit-stats ;;
    vx-cuda-dag) "$HERE/run_vx.sh" vx-cpp-cuda-dag "$c" "$B/vx-cpp" --backend=cuda --emit-stats ;;
    vx-cpu-blk)  "$HERE/run_vx.sh" vx-cpp-cpu-blk "$c" "$B/vx-cpp" --threads="$T" --fp=blocked --emit-stats ;;
    vx-cuda-blk) "$HERE/run_vx.sh" vx-cpp-cuda-blk "$c" "$B/vx-cpp" --backend=cuda --fp=blocked --emit-stats ;;
    mojo-cpu) FR=$(fref "$c")
             echo "$("$HERE/mojo/pot3d_mojo.sh" "$c" 2 --cpu --threads "$T" $FR 2>&1 | grep -E '^(mojo|compare)' | tr '\n' ' ') pre_util=$(util)" ;;
    mojo-gpu) FR=$(fref "$c"); U=$(util)
             echo "$("$HERE/mojo/pot3d_mojo.sh" "$c" 2 $FR 2>&1 | grep -E '^(mojo|compare)' | tr '\n' ' ') pre_util=$U" ;;
    vx-metal) "$HERE/run_vx.sh" vx-cpp-metal "$c" "$B/vx-cpp" --backend=metal --dag=0 --emit-stats ;;
    vxf-cpu) OMP_NUM_THREADS=$T "$HERE/run_vx.sh" vx-fortran-cpu "$c" "$B/vx-fortran-cpu" --emit-stats ;;
    vxf-gpu) "$HERE/run_vx.sh" vx-fortran-stdpar "$c" "$B/vx-fortran" --backend=gpu --emit-stats ;;
    vxjl-cpu)  "$HERE/run_vx.sh" vx-julia-cpu "$c" "$B/vx-julia" --threads="$T" --emit-stats ;;
    vxjl-cuda) "$HERE/run_vx.sh" vx-julia-cuda "$c" "$B/vx-julia" --backend=gpu --emit-stats ;;
    *) echo "unknown impl $1" ;;
  esac
}
for r in $(seq "$R"); do
  for c in $CASES; do
    for i in $IMPLS; do
      run1 "$i" "$c" 2>&1 | sed "s/^/$(date +%FT%T) round=$r impl=$i | /" | tee -a "$OUTF"
    done
  done
done
