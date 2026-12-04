source ~/cudax_bench/cudax_env.sh
cd ~/cudax_bench/simulation
G=~/cudax_bench/gpurun.sh
$G logs/pdfref.log bash batch_pdfref.sh
$G logs/pdf_diff.log python pdf_diff.py
$G logs/warp_cloth_graph.log python warp_cloth_tape.py graph
$G logs/gds_read.log ./gds_read data/gds_4g.bin 2 5
$G logs/cueq_tp.log python cueq_tp.py 32,64,128 4096,16384,65536,262144
$G logs/nvshmem_diag.log bash batch_nvshmem.sh
