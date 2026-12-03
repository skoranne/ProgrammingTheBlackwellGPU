"""Phase 0 CuTile GEMM baseline.

Targets CUDA 13.1+ `cuda.tile` / `tileiras`. The API surface follows the
tile/data-partition model described in the planning notes:
  - tensor_view / partition_view data partitioning
  - ct.load / ct.mma / ct.store tile operations
  - alignment/divisibility assumptions for TMA lowering
  - ByTarget / optimization hints for sm_100 vs sm_120/sm_121

If the local `cuda.tile` version differs, adjust the kernel decorators/launch
API in this file; scripts/check_env.py reports the installed version.
"""
from __future__ import annotations

from dataclasses import dataclass

try:
    import cuda.tile as ct
except Exception:  # noqa: BLE001
    ct = None

try:
    import torch
except Exception:  # noqa: BLE001
    torch = None


@dataclass(frozen=True)
class GemmHints:
    block_m: int
    block_n: int
    block_k: int
    num_cta_in_cga: int = 1
    occupancy: int = 2


# Architecture-aware defaults from plan.
HINTS_BY_TARGET = {
    "sm_100": GemmHints(128, 128, 64, num_cta_in_cga=2, occupancy=1),
    "sm_120": GemmHints(64, 64, 32, num_cta_in_cga=1, occupancy=2),
    "sm_121": GemmHints(64, 64, 32, num_cta_in_cga=1, occupancy=2),
}


def _require():
    if ct is None:
        raise RuntimeError("cuda.tile is not installed. Run on CUDA 13.1+ target with cuda-tile package.")
    if torch is None:
        raise RuntimeError("torch is not installed.")


if ct is not None:
    # NOTE: Exact decorator/argument names may vary by cuda.tile version.
    # The intent is: static tile shape, TMA-friendly view loads/stores, MMA accum in FP32.
    @ct.kernel
    def gemm_tile_kernel(A, B, C, M: ct.int32, N: ct.int32, K: ct.int32, BLOCK_M: ct.constexpr, BLOCK_N: ct.constexpr, BLOCK_K: ct.constexpr):
        # Grid is tile-partitioned; no threadIdx/blockIdx arithmetic in kernel body.
        pid_m = ct.program_id(0)
        pid_n = ct.program_id(1)

        # Partition views describe how tensors are tiled. The compiler lowers these
        # to TMA descriptors when alignment/divisibility assumptions hold.
        # Pseudocode/API intent:
        # A_view = ct.partition_view(A, shape=(M, K), tile=(BLOCK_M, BLOCK_K))
        # B_view = ct.partition_view(B, shape=(K, N), tile=(BLOCK_K, BLOCK_N))
        # C_view = ct.partition_view(C, shape=(M, N), tile=(BLOCK_M, BLOCK_N))
        acc = ct.zeros((BLOCK_M, BLOCK_N), dtype=ct.float32)
        for k0 in ct.range(0, K, BLOCK_K):
            a_tile = ct.load(A, (pid_m * BLOCK_M, k0), shape=(BLOCK_M, BLOCK_K))
            b_tile = ct.load(B, (k0, pid_n * BLOCK_N), shape=(BLOCK_K, BLOCK_N))
            acc = ct.mma(a_tile, b_tile, acc)  # BF16/FP16/TF32 inputs -> FP32 accum
        c_tile = ct.cast(acc, C.dtype)
        ct.store(C, (pid_m * BLOCK_M, pid_n * BLOCK_N), c_tile)


def run_gemm(a, b, out=None, hints: GemmHints | None = None):
    _require()
    if a.ndim != 2 or b.ndim != 2:
        raise ValueError("2D tensors expected")
    m, k = a.shape
    k2, n = b.shape
    if k != k2:
        raise ValueError(f"shape mismatch: {a.shape} x {b.shape}")
    c = out if out is not None else torch.empty((m, n), device=a.device, dtype=a.dtype)
    if hints is None:
        cc = torch.cuda.get_device_capability(a.device)
        hints = HINTS_BY_TARGET.get(f"sm_{cc[0]}{cc[1]}", GemmHints(64, 64, 32))
    grid = (ct.cdiv(m, hints.block_m), ct.cdiv(n, hints.block_n))
    # Launch API may be ct.launch(kernel, grid=..., ...) depending on cuda.tile version.
    gemm_tile_kernel[grid](a, b, c, m, n, k, hints.block_m, hints.block_n, hints.block_k)
    return c
