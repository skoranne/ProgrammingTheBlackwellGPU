#!/bin/bash
# run_gpu3.sh: the rest of run_gpu.sh, regrouped into fewer lock holds (the shared lock queue was
# about ten minutes per acquisition). From here on every cuOpt run preloads cuDSS 0.7.1, the
# version cuOpt 26.10 asks for (see run_gpu2.sh); PDLP itself does not call cuDSS.
source ~/cudax_bench/cudax_env.sh
cd "$(dirname "$0")"; mkdir -p logs
export LD_PRELOAD=$PWD/cudss07/lib/libcudss.so.0
G=~/cudax_bench/gpurun.sh
P() { timeout 900 python lp_bench.py "$@"; }
export -f P
step() { echo "=== $(date -Is) $*"; }

step LP pdlp large; $G logs/lp_gpu_cudss07.log bash -c 'P transp:2000:2000 cuopt:pdlp --tl 120; P transp:2000:2000 cuopt:concurrent --tl 120;
                      P pack:20000 cuopt:pdlp; P pack:100000 cuopt:pdlp; P pack:500000 cuopt:pdlp --tl 300; P pack:2000000 cuopt:pdlp --tl 300'
step TOL;           $G logs/tol_gpu_cudss07.log bash -c 'for t in 1e-2 1e-3 1e-4 1e-5 1e-6 1e-8; do P transp:300:300 cuopt:pdlp --tol $t --tl 60; P pack:100000 cuopt:pdlp --tol $t --tl 60; done;
                      for p in 0 2; do P pack:100000 cuopt:pdlp --tol 1e-4 --prec $p --tl 60; P pack:100000 cuopt:pdlp --tol 1e-6 --prec $p --tl 60; done'
step API+MILP1;     $G logs/milp_gpu_cudss07.log bash -c './cuopt_c_lp 1000 1000 1 > logs/api_c.txt; P cfl:50:200 cuopt --tl 60 --rounds 5'
step MILP2;         $G logs/milp_gpu_cudss07.log bash -c 'P cfl:100:500 cuopt --tl 60 --rounds 5'
step MILP3;         $G logs/milp_gpu_cudss07.log bash -c 'P cfl:200:1000 cuopt --tl 60 --rounds 5'
step VRP1;          $G logs/vrp_gpu.log bash -c 'for n in 100 400; do python vrp_bench.py cuopt $n 5 --runs 5; python vrp_bench.py cuopt $n 20 --runs 5; done'
step VRP2;          $G logs/vrp_gpu.log bash -c 'python vrp_bench.py cuopt 1000 5 --runs 5; python vrp_bench.py cuopt 1000 20 --runs 5'
unset LD_PRELOAD
step cuBQL;         OMP_NUM_THREADS=20 $G logs/cubql.log bash -c './cubql_bench points 1000000 1000000 1 5; ./cubql_bench points 1000000 1000000 8 5; ./cubql_bench points 4000000 4000000 1 5; ./cubql_bench points 4000000 4000000 8 5; ./cubql_bench los 2048 4 5'
step done
