# Phase 0 + Track A: CuTile Benchmark Harness and Kaporin Low-Rank Mapping

This directory implements **Phase 0** (5-way benchmark harness / toolchain gate) and the initial **Track A** CuTile mapping for **Kaporin block low-rank approximation**.

Target environment: NVIDIA GB10 / Blackwell-family GPUs with **CUDA 13.1+**, `tileiras`, `cuda.tile` Python package, PyTorch CUDA, Triton, and Nsight Compute. The development machine used to author these files may not have CUDA; scripts are written to run on the target GPU machine.

## Layout

```text
src/cutile_phase0_trackA/
  README.md
  requirements.txt
  bench/
    harness.py                 # Common timing, warmup, CSV/JSON result logging
    compare.py                 # 5-way comparison table and speedup summary
  baselines/
    cublas_gemm.py             # cuBLAS/torch.matmul upper bound
    triton_gemm.py             # Triton GEMM baseline (autotuned)
    wmma_gemm.cu               # WMMA/CUDA reference baseline
    raw_simt_gemm.cu           # Raw SIMT CUDA baseline
  cutile/
    gemm_cutile.py             # CuTile GEMM (Phase 0)
    kaporin_lowrank_cutile.py  # Track A fused residual-sketch / projection kernels
  kernels/
    kaporin_reference.py       # CPU/PyTorch reference for correctness
    metrics.py                 # Frobenius error, orthogonality, residual checks
  scripts/
    check_env.py               # Verifies tileiras/cuda.tile/torch/triton/ncu
    run_phase0_gemm.py         # Runs 5-way GEMM benchmark matrix
    run_trackA_kaporin.py      # Runs Track A low-rank benchmark/correctness
  tests/
    test_kaporin_reference.py  # Logic test (runs without CUDA)
  results/                     # Generated CSV/JSON/NCU artifacts
```

## Phase 0: 5-way GEMM replication

Implements the benchmark matrix from Yadav, Zhao, & Kumar (2026):

| Impl | Role | Expected LOC |
|---|---:|---|
| cuBLAS (`torch.matmul` / cuBLASLt) | performance upper bound | ~1 |
| Triton | leading open-source DSL | ~53-62 |
| CuTile (`cuda.tile`) | tile-centric Python DSL | ~22-60 |
| WMMA CUDA | handwritten Tensor Core baseline | ~123 |
| Raw SIMT CUDA | scalar baseline | ~32 |

Problem sizes: `M=N=K in {4096,8192,12288,16384}` plus rectangular `(M,4096,11008)` and `(M,11008,4096)`.
Dtypes: BF16, FP16, TF32 (where supported).
Protocol: 10 warmup + 50 timed iterations; 3+3 for raw SIMT; CUDA events; correctness vs FP32 reference.

## Track A: Kaporin low-rank approximation

Track A targets fused low-rank kernels where CuTile can beat unfused library calls by avoiding materialization of $M\times N$ residual intermediates.

### Math

Input: $A \in \mathbb{R}^{M\times N}$, target rank $r \ll \min(M,N)$, block rank $b_r$.

1. **Fused residual-sketch**:
   $$Y_b = A\Omega_b - U_{b-1}(V_{b-1}^T \Omega_b), \qquad E_b = A-U_{b-1}V_{b-1}^T\;\text{not materialized}$$
2. **Fused projection / Gram**:
   $$B_b = Q_b^T A - (Q_b^T U_{b-1})V_{b-1}^T, \qquad G_B = B_b B_b^T$$
3. **Cholesky-QR2**:
   $$G=Y^TY,\; R=\mathrm{chol}(G+\sigma I),\; Q=YR^{-1},\;\text{repeat once}$$
4. **Mixed precision / refinement**:
   BF16/FP16/TF32 inputs with FP32 accumulation in inner `ct.mma`; FP64 residual check / refinement where required.

### CuTile mapping

- Data partitioning through `tensor_view` / `partition_view`, not thread/warp/block indexing.
- Static tile shapes with explicit alignment assumptions for TMA: `cuda_tile.assume div_by<16>` on pointers, `div_by<128>` on extents where possible.
- `ct.load`/`ct.store` view path for TMA (`load_view_tko`/`store_view_tko` lowering); avoid pointer-gather hot paths.
- `ByTarget` / `optimization_hints` per architecture:
  - `sm_100` (B200): 128x128x64-class tiles, `num_cta_in_cga` tuned {1,2,4}, 227KB SMEM budget.
  - `sm_120/sm_121` (RTX PRO 6000 / GB10): 64x64x32 or 128x64x32, `num_cta_in_cga=1` default, occupancy tuned for 48KB/block SMEM.

## Running

```bash
python scripts/check_env.py
python scripts/run_phase0_gemm.py --dtype bf16 --sizes 4096,8192 --out results/phase0_gemm.json
python scripts/run_trackA_kaporin.py --m 8192 --n 8192 --rank 128 --block-rank 64 --dtype bf16 --out results/trackA.json
```

## Validation gates

- GEMM: max abs/rel error vs FP32 reference within dtype tolerance.
- Low-rank: `||A-UV^T||_F/||A||_F` and `||Q^TQ-I||_F` reported; Cholesky-QR2 path targets orthogonality near FP32/FP64 tolerance.
- Compiler gate: inspect `tileiras` remarks for TMA and Tensor Core MMA; fail build/CI if MMA falls back to FMA on intended tensor-core path.

## Notes

This is an implementation scaffold designed from the attached papers' constraints. CuTile API details may require adjustment to the exact installed `cuda.tile` version on the target machine; `scripts/check_env.py` reports detected versions and capabilities.