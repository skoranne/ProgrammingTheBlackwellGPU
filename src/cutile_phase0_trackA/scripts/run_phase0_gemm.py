#!/usr/bin/env python3
"""Phase 0: 5-way GEMM benchmark harness.

Runs available Python/CUDA implementations and records external CUDA baseline
commands for WMMA and raw SIMT.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from bench.harness import gbps, gemm_bytes, gemm_flops, save_results, summarize, tflops, time_callable  # noqa: E402


DTYPE_BYTES = {"fp16": 2, "bf16": 2, "tf32": 4, "fp32": 4}


def parse_sizes(s: str):
    out = []
    for part in s.split(";"):
        part = part.strip()
        if not part:
            continue
        nums = [int(x) for x in part.split(",")]
        if len(nums) == 1:
            m = n = k = nums[0]
        elif len(nums) == 3:
            m, n, k = nums
        else:
            raise ValueError(f"bad size: {part}")
        out.append((m, n, k))
    return out


def torch_dtype(name: str):
    import torch
    return {"fp16": torch.float16, "bf16": torch.bfloat16, "fp32": torch.float32, "tf32": torch.float32}[name]


def bench_impl(name, impl, fn, m, n, k, dtype, warmup, iters, ref=None):
    import torch
    out = fn()
    max_abs = max_rel = None
    passed = None
    if ref is not None:
        diff = (out.float() - ref.float()).abs()
        max_abs = float(diff.max().item())
        max_rel = float((diff / ref.float().abs().clamp_min(1e-6)).max().item())
        passed = max_rel < (5e-2 if dtype in {"fp16", "bf16", "tf32"} else 1e-3)
    times = time_callable(fn, warmup=warmup, iters=iters)
    fl = gemm_flops(m, n, k)
    by = gemm_bytes(m, n, k, DTYPE_BYTES[dtype])
    return summarize(name=f"gemm_{m}x{n}x{k}", impl=impl, dtype=dtype, shape={"m": m, "n": n, "k": k}, warmup=warmup, iters=iters, times_ms=times, tflops=tflops(fl, min(times)), gbps=gbps(by, min(times)), max_abs_err=max_abs, max_rel_err=max_rel, passed=passed, notes=name)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sizes", default="4096;8192", help="semicolon-separated M,N,K or N")
    ap.add_argument("--dtype", default="bf16", choices=list(DTYPE_BYTES))
    ap.add_argument("--warmup", type=int, default=10)
    ap.add_argument("--iters", type=int, default=50)
    ap.add_argument("--out", default="results/phase0_gemm.json")
    args = ap.parse_args()

    sizes = parse_sizes(args.sizes)
    results = []
    try:
        import torch
    except Exception as e:
        print(json.dumps({"error": f"torch unavailable: {e}", "external_baselines": ["wmma_gemm.cu", "raw_simt_gemm.cu"]}))
        return

    if not torch.cuda.is_available():
        print(json.dumps({"error": "CUDA unavailable; compile/run WMMA and raw SIMT baselines on target GPU", "external_baselines": ["wmma_gemm.cu", "raw_simt_gemm.cu"]}))
        return

    device = "cuda"
    dt = torch_dtype(args.dtype)
    for m, n, k in sizes:
        a = torch.randn((m, k), device=device, dtype=dt)
        b = torch.randn((k, n), device=device, dtype=dt)
        ref = torch.matmul(a.float(), b.float())
        # cuBLAS / torch
        from baselines.cublas_gemm import run_gemm as cublas_run
        results.append(bench_impl("cublas", "cublas_torch_matmul", lambda a=a,b=b: cublas_run(a,b), m,n,k,args.dtype,args.warmup,args.iters,ref))
        # Triton
        try:
            from baselines.triton_gemm import run_gemm as triton_run
            results.append(bench_impl("triton", "triton", lambda a=a,b=b: triton_run(a,b), m,n,k,args.dtype,args.warmup,args.iters,ref))
        except Exception as e:
            results.append(summarize(f"gemm_{m}x{n}x{k}", "triton", args.dtype, {"m":m,"n":n,"k":k}, args.warmup, args.iters, [float('nan')], passed=False, notes=f"unavailable: {e}"))
        # CuTile
        try:
            from cutile.gemm_cutile import run_gemm as cutile_run
            results.append(bench_impl("cutile", "cutile", lambda a=a,b=b: cutile_run(a,b), m,n,k,args.dtype,args.warmup,args.iters,ref))
        except Exception as e:
            results.append(summarize(f"gemm_{m}x{n}x{k}", "cutile", args.dtype, {"m":m,"n":n,"k":k}, args.warmup, args.iters, [float('nan')], passed=False, notes=f"unavailable: {e}"))

    save_results(results, ROOT / args.out)
    print(json.dumps({
        "out": str(ROOT / args.out),
        "external_baselines": {
            "wmma": "nvcc -O3 -std=c++17 -arch=sm_121 baselines/wmma_gemm.cu -o wmma_gemm",
            "raw_simt": "nvcc -O3 -std=c++17 -arch=sm_121 baselines/raw_simt_gemm.cu -o raw_simt_gemm",
        },
        "results": [r.__dict__ for r in results],
    }, indent=2))


if __name__ == "__main__":
    main()
