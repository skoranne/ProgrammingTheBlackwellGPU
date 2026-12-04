#!/bin/bash
# bench_mojo.sh [ROUNDS] [CASES] -- interleaved rounds on the GB10 of
#   mojo    pot3d_mojo (best of 2 in-process repetitions; solve_s = pot3d.jl's potfld region)
#   vx-gpu  vx-cpp --backend=gpu -m 2000000000 vc/pot3d_CASE.vc (solve_s = pot3d.nesl's cgsolve timer)
#   jl-cuda julia -t 8 pot3d.jl CASE --gpu --reps 2 (as bench_all.sh)
# One line per run, with nvidia-smi utilisation (other users) just before the run.
# Appends to results/bench_mojo_<host>.txt next to this script.
ROUNDS=${1:-3}; CASES=${2:-"small medium"}
D=$(cd "$(dirname "$0")" && pwd); P=$D/..; R=$(cd "$P/../.." && pwd)
JL=${JULIA:-$(command -v julia || echo "$HOME/.juliaup/bin/julia")}
OUT=$D/results/bench_mojo_$(hostname -s).txt; mkdir -p "$D/results"
util() { nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits 2>/dev/null | head -1; }
for r in $(seq 1 "$ROUNDS"); do
  for c in $CASES; do
    for impl in mojo vx-gpu jl-cuda; do
      u=$(util)
      case $impl in
        mojo)    line=$("$D/pot3d_mojo.sh" "$c" 2 | head -1) ;;
        vx-gpu)  t=$(mktemp); (cd "$R" && ./build/aarch64/vx-cpp --backend=gpu -m 2000000000 "workloads/pot3d/vc/pot3d_$c.vc") > "$t" 2>&1
                 line=$(python3 "$P/vx_summary.py" vx-gpu "$c" "$t" | head -1); rm -f "$t" ;;
        jl-cuda) line=$("$JL" -t 8 "$P/pot3d.jl" "$c" --gpu --reps 2 2>&1 | grep -E '^julia' | head -1) ;;
      esac
      echo "round=$r impl=$impl case=$c pre_util=$u $line" | tee -a "$OUT"
    done
  done
done
