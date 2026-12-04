source ~/cudax_bench/cudax_env.sh
cd ~/cudax_bench/simulation
G=~/cudax_bench/gpurun.sh
for r in 1 2 3; do
$G logs/pdfref.log ./pdfref/pdf_gpu 32768
$G logs/pdfref.log ./pdfref/pdf_gpu 262144
done
OMP_NUM_THREADS=1 $G logs/pdfref.log ./pdfref/pdf_cpu 32768
OMP_NUM_THREADS=20 $G logs/pdfref.log ./pdfref/pdf_cpu 32768
OMP_NUM_THREADS=20 $G logs/pdfref.log ./pdfref/pdf_cpu 262144
NVSHMEM_DEBUG=INFO $G logs/nvshmem_diag.log timeout 60 ./nvshmem_smoke
nvidia-smi --query-gpu=name,utilization.gpu --format=csv >> logs/nvshmem_diag.log
$G logs/pdf_diff.log python pdf_diff.py
$G logs/cueq_tp.log python cueq_tp.py 32,64,128 4096,16384,65536,262144
$G logs/warp_cloth_graph.log python warp_cloth_tape.py graph
$G logs/gds_read.log ./gds_read data/gds_4g.bin 2 5
