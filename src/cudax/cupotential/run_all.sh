#!/bin/bash
# run_all.sh: the measurements of the cuPotential section (through the GPU lock).
set -euo pipefail
cd "$(dirname "$0")"
R=${REF:-$HOME/OSS_DOWNLOADS/cuPotential/data/water_10k/water_10k_ref.bin}
mkdir -p logs
export OMP_NUM_THREADS=20 OMP_PROC_BIND=spread
~/cudax_bench/gpurun.sh logs/ewald_water10k.log x/cupo_ewald x/cupo_std.cubin x/cupo_fast.cubin "$R" 7
~/cudax_bench/gpurun.sh logs/ewald_scale.log   x/cupo_ewald x/cupo_std.cubin x/cupo_fast.cubin "$R" 7 --scale
