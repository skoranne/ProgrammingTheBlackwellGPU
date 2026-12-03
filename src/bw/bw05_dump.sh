#!/bin/sh
# bw05_dump.sh : keep every stage of the cuTile compilation for four kernels
# (triad, pi in FP32, FP16 matmul, Gold) and disassemble the result.
# Run on the GB10 in ~/blackwell_bench/x_bw05_tile with the CUDA_TORCH env:
#   PATH=$HOME/miniconda3/envs/CUDA_TORCH/bin:/usr/local/cuda-13.1/bin:$PATH sh bw05_dump.sh
#
# Environment variables of cuda.tile 1.2.0 (read from its sources):
#   CUDA_TILE_LOGS=CUTILEIR,TILEIR  print the cuTile IR and the Tile IR (MLIR text) to stderr
#   CUDA_TILE_DUMP_TILEIR=<dir>     write the Tile IR of every kernel as <dir>/*.tileir
#   CUDA_TILE_DUMP_BYTECODE=<dir>   write the Tile IR bytecode (the input of tileiras) as *.tileirbc
#   CUDA_TILE_TEMP_DIR=<dir>        keep tileiras' temporary files (the cubin) instead of a deleted tmp dir
#   CUDA_TILE_CACHE_DIR=<dir>       on-disk cubin cache (point it at an empty directory to force compilation)
set -e
D=dump
rm -rf $D && mkdir -p $D/tileir $D/bc $D/tmp $D/cache $D/sass
export CUDA_TILE_LOGS=CUTILEIR,TILEIR
export CUDA_TILE_DUMP_TILEIR=$D/tileir
export CUDA_TILE_DUMP_BYTECODE=$D/bc
export CUDA_TILE_TEMP_DIR=$PWD/$D/tmp
export CUDA_TILE_CACHE_DIR=$PWD/$D/cache
python bw05_triad.py 16 1024           > $D/run_triad.txt 2> $D/log_triad.txt
python bw05_pi.py 20                   > $D/run_pi.txt    2> $D/log_pi.txt
python bw05_matmul.py 256 fp16         > $D/run_mm.txt    2> $D/log_mm.txt
python bw05_gold.py 6 64 1 4           > $D/run_gold.txt  2> $D/log_gold.txt
ls -l $D/tileir $D/bc $D/tmp > $D/files.txt
for c in $D/tmp/*.cubin; do
  b=$(basename $c .cubin)
  case $b in probe*) continue;; esac     # cuda.tile's bytecode-version probes
  cuobjdump -sass $c > $D/sass/$b.sass
  cuobjdump -res-usage $c > $D/sass/$b.res 2>&1 || true
  cuobjdump -ptx $c > $D/sass/$b.ptx 2>&1 || true
  cuobjdump -elf $c | grep -E "^\.|EIATTR" | head -40 > $D/sass/$b.elf 2>&1 || true
done
# the same bytecode compiled ahead of time for the GB10 and, compile-only, for B200 (sm_100)
for bc in $D/bc/*.tileirbc; do
  b=$(basename $bc .tileirbc)
  tileiras --gpu-name=sm_121 -O3 $bc -o $D/sass/${b}_sm121.cubin && cuobjdump -sass $D/sass/${b}_sm121.cubin > $D/sass/${b}_sm121.sass
  tileiras --gpu-name=sm_100 -O3 $bc -o $D/sass/${b}_sm100.cubin && cuobjdump -sass $D/sass/${b}_sm100.cubin > $D/sass/${b}_sm100.sass || echo "sm_100 failed for $b"
done
# instruction histograms
for s in $D/sass/*.sass; do
  echo "== $s"
  grep -oE '^ +/\*[0-9a-f]+\*/ +[A-Z0-9_.]+' $s | awk '{print $2}' | sed 's/\..*//' | sort | uniq -c | sort -rn | head -25
done > $D/histograms.txt
echo done
