#!/bin/sh
# gold_profile.sh : the Nsight Systems / Nsight Compute session of the book.
# Run on the GB10 from src/gold after `make gpu stdpar fortran` and building
# gold_opt.  Everything lands in prof/.  Each step is one command that a reader
# can type; the comments say what question it answers.
set -x
export PATH=/usr/local/cuda/bin:$PATH
JULIA=${JULIA:-$HOME/.juliaup/bin/julia}
N=${N:-10}
mkdir -p prof
cd prof
# who else is on the GPU: recorded before every step (the GB10 is shared)
snap() { echo "== $(date +%H:%M:%S) $1" >> conditions.txt
         nvidia-smi --query-compute-apps=pid,process_name,used_memory --format=csv,noheader >> conditions.txt
         nvidia-smi --query-gpu=utilization.gpu,clocks.sm,power.draw --format=csv,noheader >> conditions.txt; }
rm -f conditions.txt

# 1. The whole run of each language, traced: CUDA API calls, kernels, copies,
#    unified-memory page faults, OS runtime.  --stats=true prints the summary
#    tables; the .nsys-rep file keeps every event.
UM="--cuda-um-cpu-page-faults=true --cuda-um-gpu-page-faults=true"
snap nsys; nsys profile -f true -t cuda,osrt $UM -o cuda_v0  --stats=true ../bin/gold_gpu        $N 5 > cuda_v0.stats.txt  2>&1
nsys profile -f true -t cuda,osrt $UM -o stdpar   --stats=true ../bin/gold_stdpar_gpu $N 5 > stdpar.stats.txt   2>&1
nsys profile -f true -t cuda,osrt $UM -o fortran  --stats=true ../bin/gold_f_gpu      $N 5 > fortran.stats.txt  2>&1
nsys profile -f true -t cuda,osrt     -o julia    --stats=true $JULIA ../gold.jl      $N 5 gpu > julia.stats.txt 2>&1
nsys profile -f true -t cuda,osrt     -o opt      --stats=true ../bin/gold_opt        $N 5 all > opt.stats.txt 2>&1

# 2. Per-event traces as CSV, for the timeline plots: every kernel and copy
#    with its start time and duration, and every CUDA API call.
for r in cuda_v0 stdpar fortran julia opt; do
  nsys stats -f csv -r cuda_gpu_trace,cuda_api_trace,cuda_gpu_kern_sum,cuda_api_sum \
    -o $r --force-overwrite true $r.nsys-rep > /dev/null 2>&1
done
nsys stats -f csv -r um_sum,um_total_sum,um_cpu_page_faults_sum -o stdpar_um --force-overwrite true stdpar.nsys-rep > /dev/null 2>&1
nsys stats -f csv -r um_sum,um_total_sum,um_cpu_page_faults_sum -o fortran_um --force-overwrite true fortran.nsys-rep > /dev/null 2>&1

# 3. One kernel at a time under Nsight Compute: why is the hand-written kernel
#    slower than the one nvc++ generated?  Speed-of-light, occupancy, launch,
#    compute and memory workload, warp states, instruction mix.
SEC="--section SpeedOfLight --section LaunchStats --section Occupancy --section ComputeWorkloadAnalysis \
     --section MemoryWorkloadAnalysis --section WarpStateStats --section InstructionStats --section SchedulerStats"
snap ncu; ncu $SEC --launch-skip 1 --launch-count 1 -k regex:gold_k  ../bin/gold_gpu $N 2 > ncu_cuda_v0.txt 2>&1
ncu $SEC --launch-skip 1 --launch-count 1 -k regex:gold_v1 ../bin/gold_opt $N 1 1 > ncu_cuda_v1.txt 2>&1
ncu $SEC --launch-skip 1 --launch-count 1 -k regex:gold_v2 ../bin/gold_opt $N 1 2 > ncu_cuda_v2.txt 2>&1
ncu $SEC --launch-count 4 ../bin/gold_stdpar_gpu $N 1 > ncu_stdpar.txt 2>&1
ncu $SEC --launch-count 4 ../bin/gold_f_gpu $N 1 > ncu_fortran.txt 2>&1

# 4. What the compilers produced: registers, spills, local memory
cuobjdump -res-usage ../bin/gold_gpu        > res_cuda.txt 2>&1
cuobjdump -res-usage ../bin/gold_opt        > res_opt.txt 2>&1
cuobjdump -res-usage ../bin/gold_stdpar_gpu > res_stdpar.txt 2>&1
cuobjdump -res-usage ../bin/gold_f_gpu      > res_fortran.txt 2>&1
snap end
echo finished > DONE
