#!/bin/bash
# run_all.sh: every data-science experiment of the CUDA-X chapter, each under the GPU lock.
# Before each run we wait (at most WAIT_S seconds) for the shared GPU to be quiet
# (three samples of nvidia-smi utilization below 20 %); the probe in each log records the state.
source ~/cudax_bench/cudax_env.sh
cd ~/cudax_bench/datascience; mkdir -p logs
export OMP_NUM_THREADS=20
WAIT_S=${WAIT_S:-900}
waitquiet() {
  local t0=$SECONDS q=0
  while (( SECONDS - t0 < WAIT_S )); do
    u=$(nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits)
    if (( u < 20 )); then q=$((q+1)); else q=0; fi
    (( q >= 3 )) && return 0
    sleep 5
  done
  echo "### waitquiet: timeout, GPU utilization $u %"
}
run() { local log=logs/$1.log; shift; waitquiet >> $log; ~/cudax_bench/gpurun.sh $log "$@" > /dev/null; }
step=${1:-all}
for step in ${@:-all}; do
if [[ $step == all || $step == df ]]; then
  [[ $step == df ]] || [[ -z $SKIP_DF_CUDF ]] && run df_cudf python df_ops.py --lib cudf --rows 1e6,1e7,3e7
  run df_cudfpandas  python -m cudf.pandas df_ops.py --lib pandas --rows 1e6,1e7,3e7
  run df_pandas      python df_ops.py --lib pandas --rows 1e6,1e7,3e7
fi
if [[ $step == all || $step == ml ]]; then
  run ml_a   python ml_bench.py --tasks kmeans,pca,knn
  run ml_rf  python ml_bench.py --tasks rf
  run ml_umap python ml_bench.py --tasks umap
  run ml_accel python -m cuml.accel ml_bench.py --libs sklearn --tag accel --tasks kmeans,pca,rf,knn --kmeans_n 1e6
fi
if [[ $step == all || $step == graph ]]; then
  for s in 14 16 18; do run graph_s$s python graph_bench.py --scales $s --nx_max 18 --louvain_nx_max 16; done
  run graph_big python graph_bench.py --scales 20,22 --nx_max 0
fi
if [[ $step == all || $step == vs ]]; then
  run vs_gpu   python vs_bench.py --parts gpu
  run vs_faiss python vs_bench.py --parts faiss --threads 20
  run vs_faiss10 python vs_bench.py --parts faiss --threads 10
  run vs_hnsw  python vs_bench.py --parts hnsw --threads 20
fi
if [[ $step == all || $step == io ]]; then
  run rmm    python rmm_bench.py
  run kvikio python kvikio_bench.py --gib 2
fi
echo done $step
done
