#!/bin/bash
# run_extra.sh: second cuDF / cudf.pandas pair (the first cuDF run met a heavily loaded GPU),
# the cudf.pandas profiler at 1M rows, and the API tour.
source ~/cudax_bench/cudax_env.sh
cd ~/cudax_bench/datascience; mkdir -p logs
export OMP_NUM_THREADS=20
L=~/cudax_bench/gpurun.sh
$L logs/df_cudf_b.log python df_ops.py --lib cudf --rows 1e6,1e7,3e7 > /dev/null
$L logs/df_cudfpandas_b.log python -m cudf.pandas df_ops.py --lib pandas --rows 1e6,1e7,3e7 > /dev/null
$L logs/cudfpandas_profile.txt python -m cudf.pandas --profile df_ops.py --lib pandas --rows 1e6 --rounds 1 > /dev/null
$L logs/tour.txt python tour.py > /dev/null
echo done extra
