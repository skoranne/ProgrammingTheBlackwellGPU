# CUDA-X inventory: spark-bc08 (DGX Spark, GB10)

Collected 2026-12-03. Installation: `~/cudax_bench/install_cudax.sh`. Smoke tests: `~/cudax_bench/smoke/`
(`run_all.sh` rebuilds and runs all of them; results in `*.out` and `summary.txt`). Environment: `source ~/cudax_bench/cudax_env.sh`.

## Host

| Item | Value |
|---|---|
| GPU | NVIDIA GB10, compute capability 12.1 (sm_121), 3003 MHz max SM clock, 121 GB unified memory shared with the CPU |
| Driver | 580.178.04 (`nvidia-smi`: "CUDA Version: 13.0") |
| CPU / OS | 20 Arm cores (10 Cortex-X925 + 10 Cortex-A725), Ubuntu 24.04.5 LTS, kernel 7.0.0-1025-nvidia, aarch64 (CUDA "sbsa") |
| CUDA toolkits | `/usr/local/cuda-13.0` (= `/usr/local/cuda`; its cuBLAS is 13.1.1), `/usr/local/cuda-13.1` (nvcc V13.1.115) |
| Compilers | gcc 13.3.0, cmake 3.28.3, ninja |
| Python | conda env `cudax` (Python 3.12.16, 15 GB), created for this inventory; base env untouched |
| Julia | 1.13.4 (juliaup), project `~/cudax_bench/julia` (the global environments were not changed) |
| Shared machine | other users' GPU jobs, ollama; all smoke tests use 1k-element problems |

Driver/runtime note: the pip wheels carry CUDA 13.4-13.5 user-mode libraries (cuda-runtime 13.5.37, cuBLAS 13.10)
and run on the 580 (CUDA 13.0) driver through CUDA minor-version compatibility. CUDA.jl uses its own forward-compat
driver artifact (reports driver 13.5, runtime 13.4).

## Inventory

Smoke test = file in `~/cudax_bench/smoke/`; every one runs on the GPU unless marked CPU.
Bindings: C = C/C++ API usable from this install, Py = Python, Jl = Julia (project `~/cudax_bench/julia`).

| Library | Family | Version | How installed (path / env) | Bindings | Smoke test -> result | Notes |
|---|---|---|---|---|---|---|
| cuBLAS / cuBLASLt | dense LA | 13.1.1 (system), 13.10 (pip) | `/usr/local/cuda-13.0` ; pip `nvidia-cublas` in cudax | C, Py (CuPy, nvmath), Jl (CUBLAS 13.8) | `toolkit_smoke.cu` sdot 1024 = 1024 PASS; `s_nvmath.py` matmul PASS; Jl sgemm PASS | |
| cuSOLVER (+Mg) | dense LA | 12.0.4 (sys), 12.4.1 (pip) | toolkit; pip `nvidia-cusolver` | C, Py, Jl | Cholesky 32x32 PASS; `s_cupy.py` inv PASS; Jl getrf PASS | |
| cuTENSOR | dense LA (tensor) | 2.8.1 | pip `cutensor-cu13` (`$SP/cutensor`) | C, Py (nvmath.tensor), Jl (cuTENSOR.jl, lib 2.8.0) | `s_cutensor.py` ijk,kjl->il PASS; Jl contraction PASS | CuPy 14 no longer ships `cupyx.cutensor`'s backend: use `nvmath.tensor` |
| cuSPARSE | sparse & solvers | 12.6.3 (sys), 12.9.4 (pip) | toolkit; pip | C, Py, Jl | identity-CSR SpMV PASS; Jl SpMV PASS | |
| cuSPARSELt | sparse & solvers | 0.10.0 | pip `nvidia-cusparselt-cu13` (`nvidia/cu13/lib`) | C, Py (ctypes) | `cusparselt_smoke.cu` 2:4 FP16 64^3 prune+compress+matmul, max err 9.8e-4 PASS | new wheel layout: `nvidia/cu13/{include,lib}` |
| cuDSS | sparse & solvers | 0.8.0 (tarball and pip), 1.0.0 (Julia CUDSS_jll) | `~/opt/cudss-0.8` -> tarball 0.8.0.10; pip `nvidia-cudss-cu13` 0.8.0.10 | C, Py (nvmath.sparse), Jl (CUDSS.jl 1.0) | `cudss08_smoke.cpp` SPD tridiag n=1024 residual 6.7e-16 PASS; py residual 3.7e-15 PASS; Jl PASS | 0.8 API break: `cudssDataType_t`, separate offset/index types in `cudssMatrixCreateCsr`. Tarball 0.7.1.4 left unpacked |
| AmgX | sparse & solvers | 2.5.0 | built: `~/opt/build/amgx` -> `~/opt/amgx` (sm_121); old in-tree `~/OSS_DOWNLOADS/AMGX/build` (sm_75); Jl AMGX_jll | C, Jl (AMGX.jl 0.2.2) | `s_sourcebuilds.sh` FGMRES + aggregation AMG on `examples/matrix.mtx`, residual 9.1e-15 PASS; Jl tridiag PASS | sm_121 build: solve 7.1 ms vs 33 ms for the sm_75 (PTX-JIT) build; build ~25 min at -j8 |
| cuNLS | sparse & solvers (nonlinear least squares) | 0.4.5 | C++: `~/opt/cunls` (from `~/OSS_DOWNLOADS/cuNLS/build`, sm_121, cuDSS on); Py: wheel built here `~/opt/build/pycunls/dist` | C++, Py (`pycunls`) | 36 gtests (Gauss-Newton, sparse solvers) PASS; `python -m pycunls doctor` all ok (solve 2 it., fit, cuDSS) | PyPI wheel is x86_64 only; aarch64 wheel built from source |
| cuFFT | FFT & signal | 12.0 (sys), 12.5 (pip) | toolkit; pip `nvidia-cufft` | C, Py, Jl (12.4) | FFT of delta, 1024 PASS; nvmath fft PASS | |
| cuFFTMp | FFT & signal | 12.6.0.3 | pip `nvidia-cufftmp-cu13` | C | not run | needs NVSHMEM + MPI launcher; see NVSHMEM row |
| NPP | image & video / signal | 13.0.1 (sys), 13.1.2 (pip) | toolkit; pip `nvidia-npp` | C | `nppsSum_32f_Ctx` of 1024 ones PASS | CUDA 13 NPP has only the `_Ctx` entry points |
| cuRAND | RNG | 10.4.0 (sys), 10.4.5 (pip) | toolkit; pip | C, Py, Jl | Philox uniform mean 0.503 PASS | |
| MathDx (cuBLASDx, cuFFTDx, cuSolverDx, cuRANDDx) | device-side math | libmathdx 0.5.0.7, nvidia-mathdx 25.6.0 (headers), nvmath-python 1.0.1 | pip `nvmath-python[cu13-dx]`, `nvidia-libmathdx-cu13`, `nvidia-mathdx` | C++ headers, Py (`nvmath.device` + numba-cuda) | `s_nvmath_device.py` 64-pt cuFFTDx thread FFT inside a numba-cuda kernel, err 3.8e-6 PASS | needs a workaround: nvmath 1.0.1 detects GB10 as "12.1a" and rejects it (> MAX_SUPPORTED_CC 12.1); the smoke test raises the cap to 12.1a |
| nvmath-python | dense LA / FFT / sparse (Python) | 1.0.1 | pip | Py | matmul + fft + direct_solver + tensor PASS | warns that cuDSS needs a threading layer for fast CPU-side planning |
| CuPy | data science (array) | 14.2.0 | pip `cupy-cuda13x` | Py | fft + inv PASS | CUDA-Q wants 13.6, works with 14.2 |
| cuDNN | dense LA (DL primitives) | 9.28.1 (system deb), 9.29.0 (pip) | `/lib/aarch64-linux-gnu` (libcudnn9-cuda-13); pip `nvidia-cudnn-cu13` | C, Jl (cuDNN.jl, finds 9.28) | ReLU forward 1024 with both libraries PASS | link `-lcudnn` gets the system one |
| TensorRT | dense LA (inference) | 11.5.0.63 | pip wheels downloaded to `~/OSS_DOWNLOADS/cudax_wheels`, installed in cudax | Py, C (libs in wheel) | `s_tensorrt.py` build + run ReLU engine PASS | 2.6 GB libs wheel; Holoscan inference still wants TensorRT 10 (`libnvinfer.so.10`) |
| nvCOMP | compression | 5.3.0 (pip), 5.2.0 (tarball) | pip `nvidia-nvcomp-cu13<6` + `nvidia-libnvcomp-cu13`; `~/opt/nvcomp-5.2` | Py, C | Py: 7 codecs round-trip 1 MiB (LZ4 ratio 120) PASS; C: batched LZ4 64 KiB PASS | python nvcomp 6.1 needs libnvcomp 6, but libcudf pins 5.3: pinned python nvcomp to 5.3 |
| nvJPEG / nvJPEG2000 | image & video | 13.0 (sys), 13.3.2 / 0.12 (pip) | toolkit; pip | C | handle create PASS (decode covered by nvImageCodec) | |
| nvImageCodec | image & video | 0.9.0 | pip `nvidia-nvimgcodec-cu13` | Py, C | JPEG encode 256x256 + GPU decode, mean err 0.32 PASS | |
| DALI | image & video (data loading) | 2.4.0 | pip `nvidia-dali-cuda130` | Py | GPU `fn.random.uniform` pipeline PASS | |
| CV-CUDA | image & video | 0.18.0 | pip `cvcuda-cu13` | Py, C | resize 64->32 + RGB2GRAY PASS | Holoscan pulled 0.18 over 0.19 |
| cuFile (GDS) | data science (I/O) | 1.15.0 | toolkit | C, Py (KvikIO) | `cuFileDriverOpen` PASS | compatibility mode (no nvidia-fs module) |
| KvikIO | data science (I/O) | 26.10.0 | pip `kvikio-cu13` | Py, C++ | cuFile write/read 4 KiB PASS | |
| cuDF | data science | 26.10.2 | pip `cudf-cu13` | Py | groupby-sum PASS | base env has cudf-cu12; `~/.local` has cu12 RAPIDS: env sets PYTHONNOUSERSITE=1 |
| cuML | data science | 26.10.0 | pip `cuml-cu13` | Py | KMeans k=2 PASS | |
| cuGraph / nx-cugraph | graph | 26.10.0 | pip `cugraph-cu13`, `nx-cugraph-cu13` | Py | PageRank 1024-cycle PASS; NetworkX `backend="cugraph"` PASS | |
| cuVS | vector search | 26.10.0 | pip `cuvs-cu13` | Py, C | brute force + CAGRA self-query PASS | |
| cuCIM | image & video (scientific imaging) | 26.10.0 | pip `cucim-cu13` | Py | gaussian 64x64 PASS | |
| RMM | data science (memory) | 26.10.0 | pip (dependency) | Py, C++ | via cuDF | |
| cuSpatial | data science (geo) | - | not available | - | FAIL | `cuspatial-cu13` on pypi.nvidia.com is a 0.0.0a0 placeholder (package discontinued); removed |
| cuOpt | optimization | 26.10.1 (cu13) | pip `cuopt-cu13` (+ libcuopt-mathopt); Jl cuOpt.jl 0.5.0 | Py, C, Jl (JuMP) | LP max x+y = 2.8 PASS (Py and JuMP) | pip check: libcuopt-mathopt 26.10 asks cuDSS < 0.8 but runs with 0.8. Julia needs `LD_LIBRARY_PATH` to `libcuopt_mathopt/lib64` |
| cuStateVec | quantum | 1.15.1 | pip `custatevec-cu13`; Jl cuStateVec.jl | Py, C, Jl | Hadamard on 10 qubits p = 0.5/0.5 PASS (Py, Jl) | |
| cuTensorNet | quantum | 2.15.0 (Jl lib 2.14) | pip `cutensornet-cu13` | Py, C, Jl | contract ij,jk,kl->il PASS | CUDA-Q pins 2.14, cuquantum-python 26.11 needs 2.15: both run with 2.15 |
| cuDensityMat | quantum | 0.7.1 | pip `cudensitymat-cu13` | Py, C | operator action on 1-qubit rho PASS | |
| cuPauliProp | quantum | 0.5.1 | pip `cupauliprop-cu13` | Py, C | handle create/destroy PASS | API test only |
| cuQuantum Python | quantum | 26.11.0 | pip `cuquantum-python-cu13` | Py | via the four rows above | |
| CUDA-Q | quantum | 0.17.0 | pip `cuda-quantum-cu13` (base env has 0.15) | Py, C++ (nvq++ not in wheel) | Bell state on target `nvidia`, 1000 shots only 00/11 PASS | |
| cuEquivariance | physics & simulation (equivariant NN) | 0.14.0 | pip `cuequivariance`, `-jax`, `-ops-jax-cu13`, with `jax[cuda13]` 0.12.1 | Py (JAX) | channelwise tensor product, CUDA `uniform_1d` kernel vs naive, err 9.5e-7 PASS | the torch frontend was not installed (no aarch64 cu13 PyTorch in this env) |
| JAX (XLA GPU) | (framework used by cuEquivariance) | 0.12.1 | pip `jax[cuda13]` | Py | matmul + fft PASS | set `XLA_PYTHON_CLIENT_PREALLOCATE=false`; first run without it hung 10 min |
| Warp | physics & simulation | 1.20.0 | pip `warp-lang` | Py | saxpy kernel PASS | |
| cuBQL | physics & simulation (geometry / BVH) | git 669297b | built in `~/OSS_DOWNLOADS/cuBQL/build` (arch native) | C++ (mostly header-only) | sample01 closest point: GPU == CPU on 20 queries PASS | |
| cuPotential (cupo) | physics & simulation (MD forces) | 0.3.5 | `./fetch_cupo` -> `~/OSS_DOWNLOADS/cuPotential/build` | C API (experimental), OpenMM plugin | not runnable | release runtime `libcupo.so` and LTO-IR objects are x86-64 only and need CUDA 13.4-13.5 / sm <= 120 list; no source for the runtime |
| NCCL | communication | 2.32.7 | pip `nvidia-nccl-cu13` | C, Py, Jl (NCCL.jl) | 1-rank AllReduce PASS | |
| NVSHMEM | communication | 3.8.0 | pip `nvidia-nvshmem-cu13` | C | FAIL | single-PE run without launcher: `CUDA_ERROR_ILLEGAL_ADDRESS` in init / barrier_on_stream; not retried (shared GPU, GPU healthy afterwards) |
| NVPL BLAS / LAPACK / FFT / RAND | Arm CPU (NVPL) | blas 0.6.1, lapack 0.4.1, fft 0.6.1, rand 0.6.0 (meta `nvpl` 26.10) | pip `nvpl-*` (`$SP/nvpl`) | C (FFTW-compatible FFT API), Fortran | `nvpl_smoke.c` dgemm, dpotrf, FFT of delta, Philox mean 0.4997 PASS (CPU) | wheels ship only `.so.0`: link `-l:libnvpl_blas_lp64_gomp.so.0` etc. |
| NVPL Sparse / Tensor | Arm CPU (NVPL) | sparse 0.6.1, tensor 0.3.4 | pip | C | handle create PASS (CPU) | |
| NVPL ScaLAPACK | Arm CPU (NVPL) | 0.2.5 | pip | C | load fails | BLACS layer needs an MPI (mpich / OpenMPI 3-5) that is not installed |
| NVRTC / nvJitLink | device-side math (runtime compilation) | 13.0 | toolkit | C | kernel -> LTO-IR -> linked sm_121 cubin PASS | |
| cuda-coop-cutlass | CCCL cooperative block/warp primitives (CuTe DSL) | 0.1.0 (`nvidia-cutlass-dsl` 4.9.0) | pip `cuda-coop-cutlass[cu13]` in `cudax` and `~/vcode-reimpl/.venv` | Py (`cuda.coop.cutlass`), C++ cubin (`vx-cpp --backend=coop`) | FMA triad 223.2 GB/s, dot reduce 237.3 GB/s, block scan 219.9 GB/s, 35/35 VCODE corpus PASS | native `sm_121a` SASS cubins via `cute.compile(..., options="--keep-cubin")` |
| Holoscan SDK | image & video (sensor pipelines) | 5.0.0 | pip `holoscan-cu13` (core, vision, visualization, inference) | Py, C++ | import + `Graph()` only | 5.0 replaced Application/compose with Graph -> compile -> run; `inference` needs TensorRT 10 |

## Not installed

| Item | Why |
|---|---|
| cuPQC / cuPQC-hash | download redirects to developer.nvidia.com login (`/w/compute/cupqc/redist/`); no pip package |
| cuSpatial | discontinued; only a placeholder for CUDA 13 |
| cuEquivariance torch frontend, PyTorch | no PyTorch in `cudax` (a cu130 aarch64 PyTorch 2.11 exists in env `CUDA_TORCH`, Python 3.13; not modified); JAX frontend used instead |
| Sionna | needs TensorFlow / Mitsuba; not trivial |
| cuPotential runtime | x86-64 only (see table) |
| cuFFTMp / NVSHMEM runs, NVPL ScaLAPACK | need MPI and a launcher (multi-process); installed only |

## Environment activation

```bash
source ~/cudax_bench/cudax_env.sh
```
which does:
```bash
source ~/miniconda3/etc/profile.d/conda.sh; conda activate cudax
export PYTHONNOUSERSITE=1 XLA_PYTHON_CLIENT_PREALLOCATE=false
export CUDA_HOME=/usr/local/cuda-13.0 PATH=/usr/local/cuda-13.0/bin:$PATH
SP=$CONDA_PREFIX/lib/python3.12/site-packages
export CUDAX_PIP_NVIDIA=$SP/nvidia CUDAX_CUTENSOR=$SP/cutensor NVPL_ROOT=$SP/nvpl
export CUDSS_ROOT=$HOME/opt/cudss-0.8 NVCOMP_ROOT=$HOME/opt/nvcomp-5.2 AMGX_ROOT=$HOME/opt/amgx CUNLS_ROOT=$HOME/opt/cunls
export LD_LIBRARY_PATH=$CUDSS_ROOT/lib:$NVCOMP_ROOT/lib:$AMGX_ROOT/lib:$CUNLS_ROOT/lib:$NVPL_ROOT/lib:$SP/libcuopt_mathopt/lib64:$LD_LIBRARY_PATH
alias jlcudax='~/.juliaup/bin/julia --project=$HOME/cudax_bench/julia'
```

Compile lines (all in `smoke/build_c_smokes.sh`):

| Library | Flags |
|---|---|
| toolkit libs | `nvcc -arch=sm_121 x.cu -lcublas -lcublasLt -lcufft -lcurand -lcusolver -lcusparse -lnppc -lnpps -lnvjpeg -lnvrtc -lnvJitLink -lcufile` |
| cuDNN (pip) | `-I$SP/nvidia/cudnn/include -L$SP/nvidia/cudnn/lib -l:libcudnn.so.9 -Xlinker -rpath=...` (plain `-lcudnn` = system 9.28) |
| cuSPARSELt | `-I$SP/nvidia/cu13/include -L$SP/nvidia/cu13/lib -l:libcusparseLt.so.0` |
| cuTENSOR | `-I$SP/cutensor/include -L$SP/cutensor/lib -l:libcutensor.so.2` |
| cuDSS 0.8 | `-I$CUDSS_ROOT/include -L$CUDSS_ROOT/lib -lcudss` |
| nvCOMP 5.2 | `-I$NVCOMP_ROOT/include -L$NVCOMP_ROOT/lib -lnvcomp` |
| NCCL | `-I$SP/nvidia/nccl/include -L$SP/nvidia/nccl/lib -l:libnccl.so.2` |
| NVSHMEM | `-rdc=true -I$SP/nvidia/nvshmem/include -L$SP/nvidia/nvshmem/lib -l:libnvshmem_host.so.3 -lnvshmem_device` |
| NVPL | `gcc -I$NVPL_ROOT/include -L$NVPL_ROOT/lib -l:libnvpl_blas_lp64_gomp.so.0 -l:libnvpl_blas_core.so.0 -l:libnvpl_lapack_lp64_gomp.so.0 -l:libnvpl_lapack_core.so.0 -l:libnvpl_fftw.so.0 -l:libnvpl_rand.so.0 -fopenmp` |
| AmgX | `-I$AMGX_ROOT/include -L$AMGX_ROOT/lib -lamgxsh` |
| cuNLS | CMake: `find_package(cunls)` with `CMAKE_PREFIX_PATH=$CUNLS_ROOT` |

Julia: `LD_LIBRARY_PATH=$SP/libcuopt_mathopt/lib64:$LD_LIBRARY_PATH ~/.juliaup/bin/julia --project=~/cudax_bench/julia`
(packages: CUDA 6.5.1, cuTENSOR, cuDNN, CUDSS 1.0.0, AMGX 0.2.2, cuStateVec, cuTensorNet, NCCL, cuOpt 0.5.0, JuMP).

## Source trees (task 2)

- **cuBQL** (NVIDIA, github.com/NVIDIA/cuBQL): mostly header-only CUDA/C++ library for building and traversing bounding
  volume hierarchies on the GPU, templated over dimension and scalar type (`int/float/double/long` x 2,3,4,N); layers:
  BVH types, builders (`gpuBuilder` etc.), traversal templates (lambdas), and ready queries (closest point, kNN,
  point-to-triangle-mesh distance, inside/outside, line of sight, box overlap, N-body aggregation). Already built.
- **cuNLS** (NVIDIA Isaac, github.com/nvidia-isaac/cuNLS): GPU nonlinear least squares over factor graphs with
  Euclidean and manifold states (SE(3) etc.), robust losses, equality/inequality constraints and bounds, RANSAC;
  Gauss-Newton / Levenberg-Marquardt with block-sparse Cholesky, PCG or cuDSS. C++ API (`cunls::`, `libcunls.so`) and
  Python `pycunls` (nanobind, NumPy/Warp/CuPy interop). C++ was already built and tested (ctest exit 0); Python wheel built here.
- **cuPotential** (NVIDIA, github.com/NVIDIA/cuPotential, early access): "cupo", a CUDA-X library for molecular
  force-field interactions (Coulomb / dispersion nonbonded, particle mesh, compact FFT convolution); experimental
  C API (`cupo_plan_grid`, `cupo_convolution_execute`), device header functions and an LTO-IR scalar math object,
  plus an OpenMM plugin (NonbondedForce, integrator, barostat; 2.6-4x over stock OpenMM). The repository holds only
  headers, plugin and samples; the runtime comes from the GitHub release, x86-64 only, so it cannot run on GB10 today.
- **AmgX** (NVIDIA): algebraic multigrid and Krylov solvers with JSON configs, C API; rebuilt for sm_121.

## Findings worth a paragraph in the chapter

1. Wheel layout for CUDA 13 changed: many libraries are now under `site-packages/nvidia/cu13/{include,lib}`.
2. GB10 identification: device APIs see sm_121 with the arch-specific suffix ("12.1a"); nvmath-python 1.0.1 rejects it.
3. cuDSS 0.8 C API is not source compatible with 0.7 (data type enum and CSR offset/index types); Julia's CUDSS_jll is at 1.0.
4. Binary compatibility on a new SM: AmgX built for sm_75 only still runs on sm_121 through PTX JIT, 4.6x slower solve
   than the sm_121 build here (33 ms vs 7.1 ms, first-ever run 3 s for JIT).
5. Two cuDNN copies coexist (system 9.28 deb, pip 9.29); which one loads depends on link flags / RPATH.
6. Version pins conflict across CUDA-X Python packages (CUDA-Q vs cuQuantum on cuTensorNet; cuDF vs nvCOMP; cuOpt vs
   cuDSS); `pip check` reports three, all smoke tests pass regardless.
