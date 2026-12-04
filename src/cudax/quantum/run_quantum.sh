#!/bin/bash
# run_quantum.sh: every measurement of the quantum section. Steps are grouped so that
# each takes the GPU lock once and holds it for a few minutes.
# (custatevec_direct.py and fusion_0 were run earlier, one lock each, with the same commands.)
source ~/cudax_bench/cudax_env.sh
cd ~/cudax_bench/quantum; mkdir -p results gates
G=~/cudax_bench/gpurun.sh; L=results/run_quantum.log
step() { $G $L bash -c "source ~/cudax_bench/cudax_env.sh; cd ~/cudax_bench/quantum; $1"; }
# 1. cuStateVec C API: gate bandwidth, sampler, measurement
[ -s results/custatevec_direct.json ] || step "python custatevec_direct.py 20,24,26,28,29 20 results/custatevec_direct.json"
# 2. CUDA-Q gate fusion (CUDAQ_FUSION_MAX_QUBITS <= 0: direct gate engine)
step 'for f in 0 1 2 3 4 5 6; do [ -s results/fusion_$f.json ] || CUDAQ_FUSION_MAX_QUBITS=$f python sv_cudaq_scaling.py nvidia,nvidia-fp64 26 10 3 results/fusion_$f.json; done'
# 3. hand-written OpenMP CPU baseline (same circuit), 1 / 4 / 10 threads
for n in 10 14 18 20 22 24 25 26; do python gates.py $n 10 gates/g$n.txt; done
step 'for t in 1 4 10; do for n in 10 14 18 20 22 24 25 26; do
  [ $t = 1 ] && [ $n -gt 24 ] && continue
  OMP_NUM_THREADS=$t ./sv_cpu_c64 gates/g$n.txt 3  >> results/sv_cpu.jsonl
  OMP_NUM_THREADS=$t ./sv_cpu_c128 gates/g$n.txt 3 >> results/sv_cpu.jsonl
done; done'
# 4. tensor networks
step 'TN_COSTMAX=2e13 python tn_grid_amplitude.py 4x4,5x5,6x6,7x7,8x8 8,12,16,20 3 results/tn_grid.json'
step 'python tn_chain_expect.py wide 20,24,28,32,64,128,256 6 3 results/tn_chain_wide.json; python tn_chain_expect.py chi 24 16 2 results/tn_chain_chi.json 2,4,8,16,32,64,128,256'
step 'CQ_TMAX=60 python cudaq_tensornet.py tensornet,tensornet-mps,nvidia 20,24,28,32,64,128 6 3 results/cudaq_tensornet.json'
# 5. QAOA
step 'QA_TMAX=60 python qaoa_cudaq.py time nvidia,nvidia-fp64,qpp-cpu 12,16,20,24,26 2 5 results/qaoa_time.json; python qaoa_cudaq.py opt nvidia 12,16,20,24 2 100 results/qaoa_opt.json'
# 6. Lindblad with cuDensityMat
step 'python lindblad_cudm.py check > results/lindblad_check.json; python lindblad_cudm.py traj 8 400 results/lindblad_traj.json; LB_CPUMAX=40 python lindblad_cudm.py time 4,6,8,9,10,11,12,13 10 results/lindblad_time.json'
# 7. Pauli propagation
step 'PP_TMAX=60 python pauliprop_ising.py 100 2,4,6,8,10,12 0.6 0,1e-5,1e-4,1e-3 3 results/pauliprop.json'
echo ALLDONE >> $L
