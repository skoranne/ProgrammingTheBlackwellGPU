#!/bin/bash
# cpuq.sh: CPU baselines (under the GPU lock: they share the memory bandwidth), load recorded by cpurun.sh
source ~/cudax_bench/cudax_env.sh; cd ~/cudax_bench/signal
export OMP_PROC_BIND=spread
~/cudax_bench/gpurun.sh cpu_fft.log ./fft_nvpl all 20 5 > /dev/null
~/cudax_bench/gpurun.sh cpu_fft.log ./fft_nvpl all 1 3 > /dev/null
~/cudax_bench/gpurun.sh cpu_sar.log ./sar_nvpl 1024 20 7 > /dev/null
~/cudax_bench/gpurun.sh cpu_sar.log ./sar_nvpl 8192 20 5 > /dev/null
~/cudax_bench/gpurun.sh cpu_sar.log ./sar_nvpl 1024 1 3 > /dev/null
~/cudax_bench/gpurun.sh cpu_rand.log ./rand_nvpl 20 5 > /dev/null
~/cudax_bench/gpurun.sh cpu_rand.log ./rand_nvpl 1 3 > /dev/null
~/cudax_bench/gpurun.sh cpu_img.log python image_ops.py cv2 20 > /dev/null
~/cudax_bench/gpurun.sh cpu_img.log python image_ops.py cv2 1 > /dev/null
~/cudax_bench/gpurun.sh cpu_nvcomp.log python nvcomp_bench.py cpu 3 20 > /dev/null
~/cudax_bench/gpurun.sh cpu_dali.log python media_bench.py dali cpu > /dev/null
echo done > cpuq.done
