#!/bin/bash
# run_cpu.sh: the Arm-CPU baselines (HiGHS 1.16, OR-Tools 9.15, SciPy cKDTree), 20 threads where the
# solver uses threads. Not under the GPU lock; every record carries the load average.
source ~/cudax_bench/cudax_env.sh
cd "$(dirname "$0")"; mkdir -p logs
step() { echo "=== $(date -Is) $*"; }
H() { timeout 3700 python lp_bench.py "$@"; }

step LP transp; for s in transp:100:100 transp:300:300 transp:1000:1000 transp:2000:2000; do
  H $s highs:choose --tl 600 >> logs/lp_cpu.log; H $s highs:pdlp --tl 600 >> logs/lp_cpu.log; done
step LP pack;   H pack:20000 highs:choose --tl 600 >> logs/lp_cpu.log
                H pack:20000 highs:pdlp --tl 600 >> logs/lp_cpu.log
                H pack:20000 highs:pdlp --tol 1e-4 --tl 600 >> logs/lp_cpu.log
                H pack:20000 highs:ipm --tl 600 --rounds 1 >> logs/lp_cpu.log
                H pack:100000 highs:pdlp --tl 600 >> logs/lp_cpu.log
                H pack:100000 highs:pdlp --tol 1e-4 --tl 600 >> logs/lp_cpu.log
                H pack:500000 highs:pdlp --tol 1e-4 --tl 900 --rounds 1 >> logs/lp_cpu.log
step MILP;      for s in cfl:50:200 cfl:100:500 cfl:200:1000; do H $s highs --tl 60 --rounds 5 >> logs/milp_cpu.log; done
step VRP;       for n in 100 400 1000; do for t in 5 20; do
                  python vrp_bench.py ortools $n $t --runs 5 >> logs/vrp_cpu.log; done; done
step kdtree;    for a in "1000000 1000000 1" "1000000 1000000 8" "4000000 4000000 1" "4000000 4000000 8"; do
                  python kdtree_cpu.py $a 5 >> logs/kdtree_cpu.log; done
step reference; H pack:100000 highs:choose --tl 3600 --rounds 1 >> logs/lp_ref.log
step done
