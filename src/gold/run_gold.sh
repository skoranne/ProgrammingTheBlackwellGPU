#!/bin/sh
# run_gold.sh <label> : every variant built in bin/, at n=9 (one thread and all
# threads), n=10 and n=11.  RESULT lines (with build=<program>) go to stdout,
# the check text to stderr.
# Environment: THREADS (all-core count), JULIA (command), JULIA_GPU=1 to run
# Julia on the GPU, SKIP_N11=1 to leave out n=11, LAUNCHES (GPU launches, default 1).
L=$1; T=${THREADS:-4}
run() { tag=$1; shift; echo "# $L $tag $*" >&2; "$@" | sed "s/^RESULT /RESULT build=$tag /"; }
for n in 9 10 11; do
  [ "$n" = 11 ] && [ -n "$SKIP_N11" ] && continue
  [ -x bin/gold_gpu ] && run gold_gpu ./bin/gold_gpu $n 5 ${LAUNCHES:-1}
  [ -x bin/gold_stdpar_gpu ] && run gold_stdpar_gpu ./bin/gold_stdpar_gpu $n 5
  [ -x bin/gold_f_gpu ] && run gold_f_gpu ./bin/gold_f_gpu $n 5
  [ -n "$JULIA_GPU" ] && run julia_gpu $JULIA -t $T gold.jl $n 5 gpu
  [ -x bin/gold_cpu ] && OMP_NUM_THREADS=$T run gold_cpu ./bin/gold_cpu $n 3
  [ -x bin/gold_stdpar_mc ] && OMP_NUM_THREADS=$T run gold_stdpar_mc ./bin/gold_stdpar_mc $n 3
  [ -x bin/gold_f_mc ] && OMP_NUM_THREADS=$T run gold_f_mc ./bin/gold_f_mc $n 3
  [ -x bin/gold_gf ] && run gold_gf ./bin/gold_gf $n 3
  [ -n "$JULIA" ] && run julia_cpu $JULIA -t $T gold.jl $n 3 cpu
  if [ "$n" = 9 ]; then
    [ -x bin/gold_cpu ] && OMP_NUM_THREADS=1 run gold_cpu ./bin/gold_cpu 9 2
    [ -n "$JULIA" ] && run julia_cpu $JULIA -t 1 gold.jl 9 2 cpu
  fi
done
