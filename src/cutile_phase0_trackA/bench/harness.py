"""Timing and result harness for Phase 0 / Track A benchmarks."""
from __future__ import annotations

import json
import math
import statistics
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any, Callable


@dataclass
class BenchResult:
    name: str
    impl: str
    dtype: str
    shape: dict[str, Any]
    warmup: int
    iters: int
    times_ms: list[float]
    median_ms: float
    mean_ms: float
    min_ms: float
    max_ms: float
    tflops: float | None = None
    gbps: float | None = None
    max_abs_err: float | None = None
    max_rel_err: float | None = None
    passed: bool | None = None
    notes: str = ""


def _sync_cuda() -> None:
    try:
        import torch

        if torch.cuda.is_available():
            torch.cuda.synchronize()
    except Exception:
        pass


def time_callable(fn: Callable[[], Any], warmup: int, iters: int) -> list[float]:
    for _ in range(warmup):
        fn()
    _sync_cuda()
    times: list[float] = []
    # Prefer CUDA events when available.
    try:
        import torch

        if torch.cuda.is_available():
            for _ in range(iters):
                start = torch.cuda.Event(enable_timing=True)
                end = torch.cuda.Event(enable_timing=True)
                start.record()
                fn()
                end.record()
                torch.cuda.synchronize()
                times.append(start.elapsed_time(end))
            return times
    except Exception:
        pass
    for _ in range(iters):
        t0 = time.perf_counter()
        fn()
        _sync_cuda()
        times.append((time.perf_counter() - t0) * 1000.0)
    return times


def summarize(name: str, impl: str, dtype: str, shape: dict[str, Any], warmup: int, iters: int, times_ms: list[float], **kw: Any) -> BenchResult:
    return BenchResult(
        name=name,
        impl=impl,
        dtype=dtype,
        shape=shape,
        warmup=warmup,
        iters=iters,
        times_ms=times_ms,
        median_ms=statistics.median(times_ms),
        mean_ms=statistics.fmean(times_ms),
        min_ms=min(times_ms),
        max_ms=max(times_ms),
        **kw,
    )


def gemm_flops(m: int, n: int, k: int) -> float:
    return 2.0 * m * n * k


def gemm_bytes(m: int, n: int, k: int, dtype_bytes: int) -> float:
    # Minimal read A,B + write C; does not count cache reuse.
    return float((m * k + k * n + m * n) * dtype_bytes)


def tflops(flops: float, ms: float) -> float:
    return flops / (ms * 1e-3) / 1e12


def gbps(bytes_: float, ms: float) -> float:
    return bytes_ / (ms * 1e-3) / 1e9


def save_results(results: list[BenchResult], path: str | Path) -> None:
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    p.write_text(json.dumps([asdict(r) for r in results], indent=2))


def print_table(results: list[BenchResult]) -> None:
    cols = ["name", "impl", "dtype", "shape", "median_ms", "tflops", "max_abs_err", "passed"]
    print("\t".join(cols))
    for r in results:
        row = asdict(r)
        row["shape"] = json.dumps(row["shape"], sort_keys=True)
        def fmt(v):
            if isinstance(v, float):
                if math.isnan(v) or math.isinf(v):
                    return str(v)
                return f"{v:.6g}"
            return str(v)
        print("\t".join(fmt(row.get(c)) for c in cols))
