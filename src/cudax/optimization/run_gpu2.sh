#!/bin/bash
# run_gpu2.sh: the barrier and concurrent LP runs again, with cuDSS 0.7.1 preloaded.
# cuOpt 26.10 (libcuopt_mathopt) requires nvidia-cudss-cu13 < 0.8, but the cudax env has 0.8.0.10
# (other libraries need it); with 0.8 every barrier solve fails in cudssMatrixCreateCsr (status 3).
# cudss07/ is the 0.7.1.4 sbsa tarball from ~/OSS_DOWNLOADS unpacked here; LD_PRELOAD makes the
# dynamic loader use it instead of the pip copy which the cuopt package dlopens by absolute path.
source ~/cudax_bench/cudax_env.sh
cd "$(dirname "$0")"; mkdir -p logs
export CUDSS07=$PWD/cudss07/lib/libcudss.so.0
G=~/cudax_bench/gpurun.sh
JL="$HOME/.juliaup/bin/julia --project=$HOME/cudax_bench/julia"
lp7() { local spec=$1; shift; for m in barrier concurrent; do
          LD_PRELOAD=$CUDSS07 timeout 900 python lp_bench.py $spec cuopt:$m "$@"; done; }
export -f lp7
step() { echo "=== $(date -Is) $*"; }
step LP7 transp;  $G logs/lp_gpu_cudss07.log bash -c 'lp7 transp:100:100; lp7 transp:300:300; lp7 transp:1000:1000'
step LP7 transp2000; $G logs/lp_gpu_cudss07.log bash -c 'lp7 transp:2000:2000 --tl 120'
step LP7 pack;    $G logs/lp_gpu_cudss07.log bash -c 'lp7 pack:20000 --tl 120; LD_PRELOAD=$CUDSS07 timeout 300 python lp_bench.py pack:100000 cuopt:concurrent --tl 120'
step LP7 packbar; $G logs/lp_gpu_cudss07.log bash -c 'LD_PRELOAD=$CUDSS07 timeout 300 python lp_bench.py pack:100000 cuopt:barrier --tl 120 --rounds 1'
step JuMP7;       LD_PRELOAD=$CUDSS07 $G logs/api_cudss07.log $JL jump_transp.jl 1000 1000 5
step done
