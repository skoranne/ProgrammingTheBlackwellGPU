#!/bin/bash
# post_gb10.sh -- the one-off GB10 measurements that are not part of bench_all.sh rounds:
# profiling, the upstream HDF5 testsuite case, the @nesl core, per-kernel Julia times, and the
# vx-cpp --fp=fast / --dag experiments.  Output: results/post_gb10.txt and results/profile_small/.
HERE=$(cd "$(dirname "$0")" && pwd); cd "$HERE"
JL=${JULIA:-$HOME/.juliaup/bin/julia}; B=../../build/aarch64/vx-cpp
O=results/post_gb10.txt
{
echo "== $(date +%FT%T) GPU util: $(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader)"
echo "== upstream testsuite potential_field_source_surface (HDF5 input), gfortran 8 ranks"
./fortran/run_testsuite_pfss.sh 8
echo "== @nesl PCG core (pot3d_nesljl.jl), small, 8 threads, best of 2"
"$JL" -t 8 pot3d_nesljl.jl small --reps 2 --fref "$HOME/pot3d_runs/gnu_small_np1" 2>&1 | grep -E '^(nesljl|compare)'
echo "== pot3d.jl per-kernel times (small), CPU 8 threads and CUDA"
"$JL" -t 8 julia_prof.jl small 2>&1 | tail -8
"$JL" julia_prof.jl small --gpu 2>&1 | tail -8
echo "== vx-cpp variants on small (two rounds each): --fp=fast, default dag, --dag=0"
for r in 1 2; do
  for o in "--backend=cuda --dag=0" "--backend=cuda --dag=0 --fp=fast" "--backend=cuda" \
           "--threads=8 --dag=0" "--threads=8 --dag=0 --fp=fast"; do
    $B $o --emit-stats vc/pot3d_small.vc > /tmp/pot3d_post.txt 2>&1
    echo "[$o] $(python3 vx_summary.py x small /tmp/pot3d_post.txt | head -1 | grep -oE '(iters|resid|W|solve_s|per_iter_ms)=[^ ]*' | tr '\n' ' ') d2h=$(grep -o '"bytes_d2h":[0-9]*' /tmp/pot3d_post.txt) util=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits)"
  done
done
} 2>&1 | tee -a "$O"
./profile_gb10.sh small 2>&1 | tail -5 | tee -a "$O"
