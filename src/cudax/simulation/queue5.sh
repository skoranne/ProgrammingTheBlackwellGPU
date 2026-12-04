source ~/cudax_bench/cudax_env.sh
cd ~/cudax_bench/simulation
G=~/cudax_bench/gpurun.sh
$G logs/cueq_tp2.log bash -c "python cueq_tp.py 64 16384,65536; python cueq_tp.py 128 4096,16384"
