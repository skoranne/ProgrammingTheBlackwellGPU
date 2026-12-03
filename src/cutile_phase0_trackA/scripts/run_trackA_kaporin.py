#!/usr/bin/env python3
"""Run Track A Kaporin low-rank benchmark/correctness.

CPU/reference mode always works. CuTile mode runs when cuda.tile+torch CUDA are available.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from bench.harness import save_results, summarize, time_callable  # noqa: E402
from kernels.kaporin_reference import kaporin_block_lowrank  # noqa: E402
from kernels.metrics import frobenius_rel_error, orthogonality_error  # noqa: E402


def run_reference(args):
    rng = np.random.default_rng(args.seed)
    A = rng.standard_normal((args.m, args.n)).astype(np.float32)
    if args.true_rank and args.true_rank > 0:
        U0 = rng.standard_normal((args.m, args.true_rank)).astype(np.float32)
        V0 = rng.standard_normal((args.n, args.true_rank)).astype(np.float32)
        A = (U0 @ V0.T).astype(np.float32)

    def fn():
        return kaporin_block_lowrank(A, rank=args.rank, block_rank=args.block_rank, oversample=args.oversample, seed=args.seed + 1, power_steps=args.power_steps)

    times = time_callable(fn, warmup=args.warmup, iters=args.iters)
    res = fn()
    rel = frobenius_rel_error(A, res.U, res.V)
    ortho = orthogonality_error(res.Q)
    result = summarize(
        name="kaporin_lowrank",
        impl="numpy_reference",
        dtype="float32",
        shape={"m": args.m, "n": args.n, "rank": args.rank, "block_rank": args.block_rank, "true_rank": args.true_rank},
        warmup=args.warmup,
        iters=args.iters,
        times_ms=times,
        max_abs_err=None,
        max_rel_err=rel,
        passed=rel < args.tol,
        notes=f"orthogonality={ortho:.3e}; power_steps={args.power_steps}; iters={res.iters}",
    )
    return [result]


def run_cutile(args):
    import torch
    from cutile.kaporin_lowrank_cutile import fused_residual_sketch

    if not torch.cuda.is_available():
        raise RuntimeError("CUDA not available")
    device = torch.device("cuda")
    dtype = {"bf16": torch.bfloat16, "fp16": torch.float16, "fp32": torch.float32, "tf32": torch.float32}[args.dtype]
    rng = torch.Generator(device="cpu").manual_seed(args.seed)
    A = torch.randn((args.m, args.n), generator=rng, dtype=dtype, device=device)
    Omega = torch.randn((args.n, args.block_rank), generator=rng, dtype=dtype, device=device)
    U_prev = torch.randn((args.m, args.rank // 2), generator=rng, dtype=dtype, device=device)
    V_prev = torch.randn((args.n, args.rank // 2), generator=rng, dtype=dtype, device=device)

    def fn():
        return fused_residual_sketch(A, U_prev, V_prev, Omega)

    out = fn()
    ref = A.float() @ Omega.float() - U_prev.float() @ (V_prev.float().T @ Omega.float())
    max_abs = float((out.float() - ref).abs().max().item())
    max_rel = float(((out.float() - ref).abs() / ref.abs().clamp_min(1e-6)).max().item())
    times = time_callable(fn, warmup=args.warmup, iters=args.iters)
    result = summarize(
        name="kaporin_fused_residual_sketch",
        impl="cutile",
        dtype=args.dtype,
        shape={"m": args.m, "n": args.n, "rank": args.rank, "block_rank": args.block_rank},
        warmup=args.warmup,
        iters=args.iters,
        times_ms=times,
        max_abs_err=max_abs,
        max_rel_err=max_rel,
        passed=max_rel < args.tol,
        notes="fused residual sketch: Y=A*Omega-U*(V^T*Omega)",
    )
    return [result]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--m", type=int, default=256)
    ap.add_argument("--n", type=int, default=256)
    ap.add_argument("--rank", type=int, default=32)
    ap.add_argument("--block-rank", type=int, default=16)
    ap.add_argument("--true-rank", type=int, default=16)
    ap.add_argument("--oversample", type=int, default=8)
    ap.add_argument("--power-steps", type=int, default=1)
    ap.add_argument("--warmup", type=int, default=1)
    ap.add_argument("--iters", type=int, default=3)
    ap.add_argument("--seed", type=int, default=0)
    ap.add_argument("--dtype", default="bf16")
    ap.add_argument("--tol", type=float, default=1e-3)
    ap.add_argument("--mode", choices=["reference", "cutile", "auto"], default="auto")
    ap.add_argument("--out", default="results/trackA_kaporin.json")
    args = ap.parse_args()

    mode = args.mode
    if mode == "auto":
        try:
            import torch
            import cuda.tile  # noqa: F401
            mode = "cutile" if torch.cuda.is_available() else "reference"
        except Exception:
            mode = "reference"

    results = run_cutile(args) if mode == "cutile" else run_reference(args)
    out = ROOT / args.out
    save_results(results, out)
    print(json.dumps({"mode": mode, "out": str(out), "results": [r.__dict__ for r in results]}, indent=2))


if __name__ == "__main__":
    main()
