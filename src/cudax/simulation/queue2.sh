source ~/cudax_bench/cudax_env.sh
cd ~/cudax_bench/simulation
G=~/cudax_bench/gpurun.sh
$G logs/nccl_1rank.log ./nccl_1rank
NCCL_DEBUG=INFO $G logs/nccl_1rank_debug.log ./nccl_1rank
$G logs/warp_cloth_check.log python warp_cloth_tape.py check
$G logs/warp_cloth_time.log python warp_cloth_tape.py time
$G logs/warp_compile.log python warp_pdf_nbody.py compile
$G logs/warp_compile.log python warp_pdf_nbody.py compile $(ls -d /tmp/warpcache_* | tail -1)
$G logs/gds_read.log ./gds_read data/gds_4g.bin 4 5
