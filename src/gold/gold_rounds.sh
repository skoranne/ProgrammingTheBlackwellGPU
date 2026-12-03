#!/bin/sh
# gold_rounds.sh [n=10] [rounds=4] : the four GPU versions, interleaved round
# by round, so that a change in the load of a shared GPU affects all of them.
n=${1:-10}; R=${2:-4}; JULIA=${JULIA:-$HOME/.juliaup/bin/julia}
for r in $(seq 1 $R); do
  echo "# round $r $(date +%H:%M:%S) $(nvidia-smi --query-compute-apps=process_name --format=csv,noheader | tr '\n' ' ')" >&2
  ./bin/gold_gpu $n 3        | sed "s/^RESULT /RESULT build=gold_gpu round=$r /"
  ./bin/gold_stdpar_gpu $n 3 | sed "s/^RESULT /RESULT build=gold_stdpar_gpu round=$r /"
  ./bin/gold_f_gpu $n 3      | sed "s/^RESULT /RESULT build=gold_f_gpu round=$r /"
  $JULIA gold.jl $n 3 gpu    | sed "s/^RESULT /RESULT build=julia_gpu round=$r /"
  ./bin/gold_opt $n 3 all    | sed "s/^RESULT /RESULT build=gold_opt round=$r /"
done
