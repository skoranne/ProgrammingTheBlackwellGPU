"""cuBLAS upper-bound baseline via torch.matmul/cublasLt."""
from __future__ import annotations

import torch


def run_gemm(a: torch.Tensor, b: torch.Tensor, out: torch.Tensor | None = None) -> torch.Tensor:
    # torch.matmul dispatches to cuBLAS/cuBLASLt for supported CUDA dtypes/shapes.
    if out is None:
        return torch.matmul(a, b)
    torch.matmul(a, b, out=out)
    return out


def make_inputs(m: int, n: int, k: int, dtype: torch.dtype, device: str = "cuda"):
    a = torch.randn((m, k), device=device, dtype=dtype)
    b = torch.randn((k, n), device=device, dtype=dtype)
    return a, b
