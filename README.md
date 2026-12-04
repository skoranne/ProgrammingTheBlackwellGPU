This repository contains nvfortran based experiments on the GB10 Blackwell
also called the DGX Spark.

The problems are chosen to explain ISO language features which map well
onto the GPU.

-- Sandeep

Steps to setup the compiler toolchain

export MODULEPATH=/opt/nvidia/hpc_sdk/modulefiles/:$MODULEPATH

---------------------------------------------- /opt/nvidia/hpc_sdk/modulefiles -----------------------------------------------
nvhpc-byo-compiler/25.9  nvhpc-hpcx-cuda13/25.9  nvhpc-hpcx/25.9  nvhpc-nompi/25.9  nvhpc/25.9  

----------------------------------------------- /usr/share/modules/modulefiles -----------------------------------------------
dot  module-git  module-info  modules  null  use.own  
module load nvhpc-hpcx-cuda13/25.9

nvfortran 25.9-0 linuxarm64 target on aarch64 Linux -tp generic 
NVIDIA Compilers and Tools
Copyright (c) 2025, NVIDIA CORPORATION & AFFILIATES.  All rights reserved.

## Where the code of the book lives

Everything the book runs or discusses is under `src/`, except the NESL
compiler and its VCODE runtime, which are in the separate `nesl` repository:

- `src/bench/`: the thirteen kernels, `run_cpu.sh`, `run_gpu.sh`, `run_scale.sh`.
- `src/Chapter*/`, `src/compilers/`, `src/gold/`, `src/bw/`, `src/cutile_phase0_trackA/`: chapter programs.
- `src/bw/bw07/`: the NESL Qwen model, `prep.py` and the comparison scripts of bw07.
- `src/pot3d/`: the POT3D ports and benchmark scripts (upstream `pot3d.F90` is not copied).
- `src/cudax/`: the CUDA-X chapter, one directory per family, plus `gpurun.sh`.
- `src/juliaxls/`: snapshots of the JuliaXLS GateSim and placer code quoted in ch20 and ch22.
- `book/artifacts/gb10/cudax/smoke/`: the CUDA-X smoke tests; `install_cudax.sh` and `cudax_env.sh` beside them.

Third-party code that the text mentions (CUDA and CUTLASS headers, CUDA.jl,
cuTile samples, POT3D upstream, cuPotential headers) is not copied; the text
names the version used.
