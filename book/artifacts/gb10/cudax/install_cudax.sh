#!/bin/bash
# Reproduce the CUDA-X installation on spark-bc08 (DGX Spark, GB10 sm_121, aarch64/sbsa, driver 580.178, CUDA 13.0 in /usr/local).
# User space only (no sudo). These are the commands that were run on 2026-12-03, in order.
set -u
B=~/cudax_bench; mkdir -p $B/smoke $B/logs ~/opt/build ~/OSS_DOWNLOADS/cudax_wheels
source ~/miniconda3/etc/profile.d/conda.sh

# 1. Dedicated conda env (python 3.12: every aarch64 cu13 wheel exists for it). The user site
#    ~/.local/lib/python3.12 holds cu12 RAPIDS/CuPy packages that shadow the env, so turn it off.
conda create -y -n cudax python=3.12 pip
conda env config vars set PYTHONNOUSERSITE=1 -n cudax
conda activate cudax; export PYTHONNOUSERSITE=1

# pipone.sh: install each spec separately from pypi.org + pypi.nvidia.com, log OK/FAIL
cat > $B/pipone.sh <<'EOS'
#!/bin/bash
source ~/miniconda3/etc/profile.d/conda.sh; conda activate cudax; export PYTHONNOUSERSITE=1
for p in "$@"; do
  if pip install --extra-index-url https://pypi.nvidia.com "$p" > ~/cudax_bench/logs/pip_$(echo $p|tr '/[]=<>' '______').log 2>&1; then
    echo "OK   $p"; else echo "FAIL $p :: $(grep -E 'ERROR' ~/cudax_bench/logs/pip_$(echo $p|tr '/[]=<>' '______').log | head -2 | tr '\n' ' ')"; fi
done
EOS
chmod +x $B/pipone.sh

# 2. Math, solvers, compression, imaging (batch 1)
$B/pipone.sh cupy-cuda13x "nvmath-python[cu13]" cutensor-cu13 nvidia-cusparselt-cu13 nvidia-cudnn-cu13 nvidia-cudss-cu13 \
  nvidia-nvshmem-cu13 nvidia-cufftmp-cu13 nvidia-libmathdx-cu13 nvidia-nvcomp-cu13 nvidia-nvimgcodec-cu13 nvidia-nccl-cu13 \
  nvidia-curand nvidia-cufft nvidia-npp nvidia-nvjpeg
# 3. Quantum, data loading, vision, simulation, NVPL (batch 2)
$B/pipone.sh cuquantum-python-cu13 cudensitymat-cu13 custatevec-cu13 cupauliprop-cu13 cuda-quantum-cu13 nvidia-dali-cuda130 \
  cvcuda-cu13 warp-lang cuequivariance nvpl nvpl-blas nvpl-lapack nvpl-fft nvpl-sparse nvpl-rand nvpl-tensor nvpl-scalapack
# 4. RAPIDS, cuOpt, JAX + cuEquivariance (batch 3)
$B/pipone.sh cudf-cu13 cuml-cu13 cugraph-cu13 nx-cugraph-cu13 cuvs-cu13 cucim-cu13 cuspatial-cu13 kvikio-cu13 cuopt-cu13 \
  "jax[cuda13]" cuequivariance-jax cuequivariance-ops-jax-cu13 cffi geopandas networkx
# cuspatial-cu13 installs only a 0.0.0a0 placeholder (cuSpatial is not published for CUDA 13): remove it
pip uninstall -y cuspatial-cu13
# 5. Fix-ups (batch 4): python nvCOMP must match libnvcomp 5.3 pinned by libcudf; cuquantum-python wants cutensornet>=2.15;
#    MathDx headers for nvmath.device; Holoscan 5.0 meta package (pulls cvcuda 0.18 and NPP 13.1)
$B/pipone.sh "nvidia-nvcomp-cu13<6" "cutensornet-cu13>=2.15,<3" "nvmath-python[cu13-dx]" nvidia-mathdx holoscan-cu13
# 6. TensorRT 11.5 for cu13/aarch64: the 2.6 GB libs wheel stalls inside pip install; download first (resumable), then install
(cd ~/OSS_DOWNLOADS/cudax_wheels && pip download --no-deps --extra-index-url https://pypi.nvidia.com \
   tensorrt-cu13-libs==11.5.0.63 tensorrt-cu13-bindings tensorrt-cu13==11.5.0.63 -d .)
$B/pipone.sh ~/OSS_DOWNLOADS/cudax_wheels/tensorrt_cu13_libs-11.5.0.63-py3-none-manylinux_2_35_aarch64.whl \
  ~/OSS_DOWNLOADS/cudax_wheels/tensorrt_cu13_bindings-11.5.0.63-cp312-none-manylinux_2_35_aarch64.whl \
  ~/OSS_DOWNLOADS/cudax_wheels/tensorrt_cu13-11.5.0.63.tar.gz

# 7. Tarballs already in ~/OSS_DOWNLOADS (sbsa, cuda13): expose them under ~/opt
ln -sfn ~/OSS_DOWNLOADS/libcudss-linux-sbsa-0.8.0.10_cuda13-archive ~/opt/cudss-0.8
ln -sfn ~/OSS_DOWNLOADS/nvcomp-linux-sbsa-5.2.0.10_cuda13-archive   ~/opt/nvcomp-5.2

# 8. AmgX 2.5.0 rebuilt for sm_121 out of tree (the in-tree build/ was sm_75 only: PTX JIT on first use)
cmake -S ~/OSS_DOWNLOADS/AMGX -B ~/opt/build/amgx -DCMAKE_BUILD_TYPE=Release -DCMAKE_CUDA_ARCHITECTURES=121 \
  -DCMAKE_CUDA_COMPILER=/usr/local/cuda-13.0/bin/nvcc -DCMAKE_INSTALL_PREFIX=$HOME/opt/amgx
(cd ~/opt/build/amgx && nice -n 10 make -j8 amgxsh amgx_capi && make install)

# 9. cuNLS: C++ library was already built (~/OSS_DOWNLOADS/cuNLS/build, installed in ~/opt/cunls, ctest passed).
#    The Python wheel (pycunls-cu13) is x86_64-only on PyPI: build it for aarch64 / sm_121 from source
(cd ~/OSS_DOWNLOADS/cuNLS/python && \
 CMAKE_ARGS="-DCMAKE_CUDA_COMPILER=/usr/local/cuda-13.0/bin/nvcc -DCMAKE_CUDA_ARCHITECTURES=121-real" CMAKE_BUILD_PARALLEL_LEVEL=8 \
 pip wheel . --no-deps -w ~/opt/build/pycunls/dist --config-settings=build-dir=$HOME/opt/build/pycunls/build)
$B/pipone.sh ~/opt/build/pycunls/dist/pycunls_cu13-0.4.5-cp312-cp312-linux_aarch64.whl

# 10. cuBQL: already built in ~/OSS_DOWNLOADS/cuBQL/build (CUBQL_CUDA_ARCHITECTURES=native); nothing to do.
# 11. cuPotential: fetch the release runtime (libcupo.so + LTO-IR math objects). It is x86-64 only and needs CUDA >= 13.4:
(cd ~/OSS_DOWNLOADS/cuPotential && ./fetch_cupo)    # -> build/libcupo.so.0.3.5: ELF x86-64, unusable on aarch64

# 12. Julia side (project env, not the global one): CUDA.jl + CUDA-X wrappers, cuOpt.jl 0.5 (uses libcuopt_mathopt)
mkdir -p $B/julia && cd $B/julia && ~/.juliaup/bin/julia --project=. -e 'using Pkg;
  Pkg.add(["CUDA", "cuTENSOR", "cuDNN", "CUDSS", "AMGX", "cuStateVec", "cuTensorNet", "NCCL", "JuMP"]);
  Pkg.add(name="cuOpt", version="0.5"); Pkg.precompile()'

# 13. Smoke tests: ~/cudax_bench/smoke/run_all.sh  (summary in ~/cudax_bench/smoke/summary.txt)
