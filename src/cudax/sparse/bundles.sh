#!/bin/bash
# bundles.sh <name>...: one bundle of GPU experiments, run as a whole under the CUDA-X GPU lock by
# run_gpu_all.sh (few lock acquisitions on the busy shared machine, each a few minutes long).
source ~/cudax_bench/cudax_env.sh; cd ~/cudax_bench/sparse
poisson4() {  # g rounds: the four GPU solvers, in the order given by $ORDER
  for s in ${ORDER:-cudss cg cls agg}; do
    case $s in
      cudss) if [ $1 -le 96 ]; then ./poisson_gpu cudss $1 $2
             else echo "### cuDSS skipped at g=$1: the factor would exceed the 20 GB memory budget of the shared GPU"; fi ;;
      cg) ./poisson_gpu cg $1 $2 ;;
      cls) ./poisson_gpu amgx $1 $2 amgx_pcg_classical.json ;;
      agg) ./poisson_gpu amgx $1 $2 amgx_pcg_aggregation.json ;;
    esac
  done
}
for B in "$@"; do
case $B in
  small1) for g in 32 48 64; do poisson4 $g 3; done
          ./spmv_gpu poisson 32 3; ./lt_bench 1024 1024 1024 3; ./cunls_ba 6 800 2 schur ;;
  g96_1)  poisson4 96 3 ;;
  g128_1) poisson4 128 3 ;;
  small2) for g in 64 48 32; do ORDER="agg cls cg cudss" poisson4 $g 3; done ;;
  g96_2)  ORDER="agg cls cg cudss" poisson4 96 3 ;;
  g128_2) ORDER="agg cls cg cudss" poisson4 128 3 ;;
  amgxstats)
    for c in amgx_pcg_classical_noaggr.json amgx_pcg_classical_d1.json; do ./poisson_gpu amgx 64 1 $c; done
    for g in 32 48 64 96 128; do
      ./poisson_gpu amgx $g 1 amgx_pcg_classical_stats.json; ./poisson_gpu amgx $g 1 amgx_pcg_aggregation_stats.json
    done ;;
  sm75)
    for pass in 1 2; do for g in 64 128; do
      echo "### AmgX library: sm_75 build (~/OSS_DOWNLOADS/AMGX/build)"
      LD_LIBRARY_PATH=$HOME/OSS_DOWNLOADS/AMGX/build:$LD_LIBRARY_PATH ./poisson_gpu amgx $g 3 amgx_pcg_classical.json
      echo "### AmgX library: sm_121 build (~/opt/amgx)"
      ./poisson_gpu amgx $g 3 amgx_pcg_classical.json
    done; done ;;
  oldbuild)   # the older AmgX library: classical (fails on the sm_121 build) and aggregation, both builds
    OLD=$HOME/OSS_DOWNLOADS/AMGX/build
    for pass in 1 2; do for g in 32 48 64 96 128; do
      echo "### AmgX library: older build ($OLD)"
      LD_LIBRARY_PATH=$OLD:$LD_LIBRARY_PATH ./poisson_gpu amgx $g 3 amgx_pcg_classical.json
      LD_LIBRARY_PATH=$OLD:$LD_LIBRARY_PATH ./poisson_gpu amgx $g 3 amgx_pcg_aggregation.json
    done; done
    LD_LIBRARY_PATH=$OLD:$LD_LIBRARY_PATH ./poisson_gpu amgx 128 1 amgx_pcg_classical_stats.json ;;
  jit)   # wall time of a whole process: older build with the CUDA JIT cache disabled / enabled, sm_121 build
    OLD=$HOME/OSS_DOWNLOADS/AMGX/build
    for pass in 1 2 3; do
      echo "### older build, CUDA_CACHE_DISABLE=1"
      /usr/bin/time -f "WALL %e s" env CUDA_CACHE_DISABLE=1 LD_LIBRARY_PATH=$OLD:$LD_LIBRARY_PATH ./poisson_gpu amgx 64 1 amgx_pcg_aggregation.json
      echo "### older build, JIT cache enabled"
      /usr/bin/time -f "WALL %e s" env LD_LIBRARY_PATH=$OLD:$LD_LIBRARY_PATH ./poisson_gpu amgx 64 1 amgx_pcg_aggregation.json
      echo "### sm_121 build"
      /usr/bin/time -f "WALL %e s" ./poisson_gpu amgx 64 1 amgx_pcg_aggregation.json
    done ;;
  spmv)
    for g in 64 96 128 160; do ./spmv_gpu poisson $g 7; done
    for n in 1000000 4000000; do ./spmv_gpu rand $n 7; done ;;
  lt)
    for pass in 1 2; do
      for s in 1024 2048 4096 8192 16384; do ./lt_bench $s $s $s 5; done
      for nn in 16 128 2048; do ./lt_bench 8192 $nn 8192 5; done
    done ;;
  cunls1|cunls2)
    for pn in "6 800" "16 2000" "32 5000" "64 10000"; do
      for s in schur chol cudss pcg; do
        d=""; [ $B = cunls1 ] && [ $s = schur ] && d=ba_${pn/ /_}.bin
        ./cunls_ba $pn 3 $s $d
      done
    done ;;
esac
echo "### bundle $B done"
done
