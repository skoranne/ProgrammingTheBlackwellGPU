#!/bin/bash
# Run every smoke test; results in *.out and summary.txt. Keep GPU work tiny: the GB10 is shared.
source ~/miniconda3/etc/profile.d/conda.sh; conda activate cudax
export PYTHONNOUSERSITE=1 XLA_PYTHON_CLIENT_PREALLOCATE=false
cd ~/cudax_bench/smoke
./build_c_smokes.sh > /dev/null 2>&1
for f in s_cupy s_nvmath s_nvmath_device s_cutensor s_cudss s_nvcomp s_nvimgcodec s_cusparselt s_custatevec s_cuquantum s_cudensitymat \
         s_cupauliprop s_cudaq s_dali s_cvcuda s_warp s_rapids s_cuopt s_jax s_cuequivariance s_tensorrt s_holoscan s_nvpl_extra; do
  timeout 600 python $f.py > $f.out 2>&1; done
python -m pycunls doctor > s_pycunls.out 2>&1
./s_sourcebuilds.sh > s_sourcebuilds.out 2>&1
LD_LIBRARY_PATH=$CONDA_PREFIX/lib/python3.12/site-packages/libcuopt_mathopt/lib64:$LD_LIBRARY_PATH timeout 900 ~/.juliaup/bin/julia --project=$HOME/cudax_bench/julia s_julia.jl > s_julia.out 2>&1
grep -hE "PASS|FAIL|ready" *.out | grep -v "^\[" > summary.txt; cat summary.txt
