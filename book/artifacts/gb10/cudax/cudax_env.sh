# source ~/cudax_bench/cudax_env.sh   -- everything needed to use the CUDA-X stack on spark-bc08
source ~/miniconda3/etc/profile.d/conda.sh
conda activate cudax                                   # sets PYTHONNOUSERSITE=1 (env var stored in the env)
export PYTHONNOUSERSITE=1                              # ~/.local/lib/python3.12 has cu12 RAPIDS/CuPy that would shadow the env
export XLA_PYTHON_CLIENT_PREALLOCATE=false             # JAX otherwise grabs 75% of the 121 GB unified memory (shared host)
export CUDA_HOME=/usr/local/cuda-13.0 PATH=/usr/local/cuda-13.0/bin:$PATH
SP=$CONDA_PREFIX/lib/python3.12/site-packages
export CUDAX_PIP_NVIDIA=$SP/nvidia                     # pip CUDA-X libs: nvidia/cu13/{include,lib} (cuSPARSELt, cuBLAS 13.10 ...),
                                                       #   nvidia/{cudnn,nccl,nvshmem,cufftmp,cudss,...}/{include,lib}
export CUDAX_CUTENSOR=$SP/cutensor                     # cuTENSOR 2.8 include/ lib/
export NVPL_ROOT=$SP/nvpl                              # NVPL include/ lib/ (only .so.0 files: link with -l:libnvpl_xxx.so.0)
export CUDSS_ROOT=$HOME/opt/cudss-0.8 NVCOMP_ROOT=$HOME/opt/nvcomp-5.2 AMGX_ROOT=$HOME/opt/amgx CUNLS_ROOT=$HOME/opt/cunls
export CUBQL_ROOT=$HOME/OSS_DOWNLOADS/cuBQL            # header-only + build/ samples
export LD_LIBRARY_PATH=$CUDSS_ROOT/lib:$NVCOMP_ROOT/lib:$AMGX_ROOT/lib:$CUNLS_ROOT/lib:$NVPL_ROOT/lib:$SP/libcuopt_mathopt/lib64:${LD_LIBRARY_PATH:-}
alias jlcudax='~/.juliaup/bin/julia --project=$HOME/cudax_bench/julia'   # Julia 1.13 project with CUDA.jl + wrappers
