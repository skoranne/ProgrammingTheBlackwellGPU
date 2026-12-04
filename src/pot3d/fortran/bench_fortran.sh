#!/bin/bash
# bench_fortran.sh ROUNDS "CASES" "CONFIGS" -- interleaved rounds of run_fortran.sh.
#   CONFIGS: space-separated VARIANT:NRANKS, e.g. "gnu:1 gnu:16 nv-gpu:1"
# Appends every summary line to ../results/fortran_<host>.txt; report the fastest per config.
HERE=$(cd "$(dirname "$0")" && pwd)
R=${1:-3}; CASES=${2:-"small medium"}; CONFIGS=${3:-"gnu:1 nv-gpu:1"}
OUTF=$HERE/../results/fortran_$(hostname -s).txt; mkdir -p "$(dirname "$OUTF")"
for r in $(seq "$R"); do
  for c in $CASES; do
    for cf in $CONFIGS; do
      v=${cf%%:*}; n=${cf##*:}
      line=$("$HERE/run_fortran.sh" "$v" "$c" "$n") && echo "$(date +%FT%T) round=$r $line" | tee -a "$OUTF"
    done
  done
done
