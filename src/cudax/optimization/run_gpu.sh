#!/bin/bash
# run_gpu.sh: every timed GPU experiment of the optimization section, one gpurun.sh lock per item.
# Results (JSON lines + co-tenant records) go to logs/*.log; run from ~/cudax_bench/optimization.
source ~/cudax_bench/cudax_env.sh
cd "$(dirname "$0")"; mkdir -p logs
G=~/cudax_bench/gpurun.sh
JL="$HOME/.juliaup/bin/julia --project=$HOME/cudax_bench/julia"
lp() {  # lp LOG SPEC METHODS... (extra options after --)
  local log=$1 spec=$2; shift 2; local opts=(); local ms=()
  while [ $# -gt 0 ]; do if [ "$1" = "--" ]; then shift; opts=("$@"); break; fi; ms+=("$1"); shift; done
  for m in "${ms[@]}"; do timeout 900 python lp_bench.py $spec cuopt:$m "${opts[@]}"; done
}
export -f lp
step() { echo "=== $(date -Is) $*"; }

step LP transp small;  $G logs/lp_gpu.log bash -c 'lp x transp:100:100 pdlp barrier concurrent; lp x transp:300:300 pdlp barrier concurrent'
step LP transp 1000;   $G logs/lp_gpu.log bash -c 'lp x transp:1000:1000 pdlp barrier concurrent'
step LP transp 2000;   $G logs/lp_gpu.log bash -c 'lp x transp:2000:2000 pdlp barrier concurrent -- --tl 120'
step LP pack small;    $G logs/lp_gpu.log bash -c 'lp x pack:20000 pdlp barrier concurrent -- --tl 120; lp x pack:100000 pdlp concurrent -- --tl 120'
step LP pack barrier;  $G logs/lp_gpu.log bash -c 'lp x pack:100000 barrier -- --tl 120 --rounds 1'
step LP pack large;    $G logs/lp_gpu.log bash -c 'lp x pack:500000 pdlp -- --tl 300; lp x pack:2000000 pdlp -- --tl 300'
step TOL;              $G logs/tol_gpu.log bash -c 'for t in 1e-2 1e-3 1e-4 1e-5 1e-6 1e-8; do lp x transp:1000:1000 pdlp -- --tol $t --tl 120; lp x pack:100000 pdlp -- --tol $t --tl 120; done'
step PREC;             $G logs/tol_gpu.log bash -c 'for p in 0 1 2; do for t in 1e-4 1e-6; do lp x pack:100000 pdlp -- --tol $t --prec $p --tl 120; lp x transp:1000:1000 pdlp -- --tol $t --prec $p --tl 120; done; done'
step C API;            $G logs/api.log ./cuopt_c_lp 1000 1000 1
step JuMP;             $G logs/api.log $JL jump_transp.jl 1000 1000 5
step MILP 50x200;      $G logs/milp_gpu.log python lp_bench.py cfl:50:200 cuopt --tl 60 --rounds 5
step MILP 100x500;     $G logs/milp_gpu.log python lp_bench.py cfl:100:500 cuopt --tl 60 --rounds 5
step MILP 200x1000;    $G logs/milp_gpu.log python lp_bench.py cfl:200:1000 cuopt --tl 60 --rounds 5
for n in 100 400 1000; do
  step VRP $n;         $G logs/vrp_gpu.log bash -c "python vrp_bench.py cuopt $n 5 --runs 5; python vrp_bench.py cuopt $n 20 --runs 5"
done
step cuBQL points;     OMP_NUM_THREADS=20 $G logs/cubql.log bash -c './cubql_bench points 1000000 1000000 1 5; ./cubql_bench points 1000000 1000000 8 5; ./cubql_bench points 4000000 4000000 1 5; ./cubql_bench points 4000000 4000000 8 5'
step cuBQL los;        OMP_NUM_THREADS=20 $G logs/cubql.log ./cubql_bench los 2048 4 5
step done
