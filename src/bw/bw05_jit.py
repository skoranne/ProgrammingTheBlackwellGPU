# bw05_jit.py : what the first call of a cuTile kernel costs.  The first launch
# for a new set of constant arguments / dtypes compiles: Python AST -> cuTile IR
# -> Tile IR bytecode -> tileiras -> cubin -> cuLibraryLoad.  Later launches
# reuse the in-process kernel; a new process finds the cubin in the disk cache
# (CUDA_TILE_CACHE_DIR, default ~/.cache/cutile) if it is enabled.
# Usage: CUDA_TILE_CACHE_DIR=<dir> python bw05_jit.py
import time

import cuda.tile as ct
import torch

from bw05_matmul import cutile_mm
from bw05_triad import triad_kernel


def timed(f):
    torch.cuda.synchronize()
    t0 = time.perf_counter()
    f()
    torch.cuda.synchronize()
    return time.perf_counter() - t0


def main():
    n = 1 << 20
    a = torch.zeros(n, device="cuda", dtype=torch.float64)
    b = torch.ones(n, device="cuda", dtype=torch.float64)
    c = torch.ones(n, device="cuda", dtype=torch.float64)
    s = torch.cuda.current_stream()
    f = lambda: ct.launch(s, (n // 1024, 1, 1), triad_kernel, (a, b, c, 3.0, 1024))  # noqa: E731
    print(f"JIT triad first={timed(f) * 1e3:.1f} ms second={timed(f) * 1e3:.3f} ms third={timed(f) * 1e3:.3f} ms")
    A = torch.zeros(1024, 1024, device="cuda", dtype=torch.float16)
    C = torch.empty_like(A)
    g = lambda: cutile_mm(A, A, C, 128, 128, 64, 0)  # noqa: E731
    print(f"JIT mm16 first={timed(g) * 1e3:.1f} ms second={timed(g) * 1e3:.3f} ms third={timed(g) * 1e3:.3f} ms")


if __name__ == "__main__":
    main()
