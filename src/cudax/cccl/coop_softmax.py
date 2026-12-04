# coop_softmax.py : cuda.coop block primitives inside a numba-cuda kernel:
# the fused row softmax of cccl_bench.cu (fused_block), written in Python, against CuPy.
#   PYTHONPATH=<side install of cuda-cccl 1.0.0> python coop_softmax.py [rounds]
# cuda.coop is not in the cuda-cccl 1.2/1.3 wheels (only cuda.compute); 1.0.0 has it as
# cuda.coop._experimental (make_reduce, make_sum, ...). 0.3.4 (cuda.coop.block.reduce) fails with
# numba-cuda 0.30 ("_Linker has no attribute new"). So it is used from a --target install of 1.0.0.
import math
import sys
import time

import numpy as np
import cupy as cp
import numba
from numba import cuda
import cuda.coop._experimental as coop

BLOCK = 256
rounds = int(sys.argv[1]) if len(sys.argv) > 1 else 7


def fmax(a, b):
    return a if a > b else b


def make_kernel(items):
    t0 = time.perf_counter()
    block_max = coop.block.make_reduce(numba.float32, BLOCK, fmax)
    block_sum = coop.block.make_sum(numba.float32, BLOCK)

    @cuda.jit(link=block_max.files + block_sum.files)
    def softmax_k(x, y, cols):
        row = cuda.blockIdx.x
        tid = cuda.threadIdx.x
        bc = cuda.shared.array(1, numba.float32)
        v = cuda.local.array(items, numba.float32)
        for i in range(items):  # coalesced: element tid + i*BLOCK of the row
            v[i] = x[row * cols + tid + i * BLOCK]
        m = v[0]
        for i in range(1, items):
            m = max(m, v[i])
        m = block_max(m)  # valid in thread 0 only
        if tid == 0:
            bc[0] = m
        cuda.syncthreads()
        m = bc[0]
        s = numba.float32(0.0)
        for i in range(items):
            v[i] = math.exp(v[i] - m)
            s += v[i]
        s = block_sum(s)
        cuda.syncthreads()
        if tid == 0:
            bc[0] = s
        cuda.syncthreads()
        inv = numba.float32(1.0) / bc[0]
        for i in range(items):
            y[row * cols + tid + i * BLOCK] = v[i] * inv

    return softmax_k, time.perf_counter() - t0


def timed(f):
    cp.cuda.Stream.null.synchronize()
    t = time.perf_counter()
    f()
    cp.cuda.Stream.null.synchronize()
    return time.perf_counter() - t


def cupy_softmax(x):
    e = cp.exp(x - x.max(axis=1, keepdims=True))
    return e / e.sum(axis=1, keepdims=True)


for cols in (1024, 4096):
    n = 1 << 26
    rows = n // cols
    rng = np.random.default_rng(3)
    h = (rng.random(n, dtype=np.float32) * 8 - 4).reshape(rows, cols)
    x = cp.asarray(h)
    y = cp.empty_like(x)
    k, t_make = make_kernel(cols // BLOCK)
    t_first = timed(lambda: k[rows, BLOCK](x.ravel(), y.ravel(), cols))  # numba JIT + link happen here
    ref = np.exp(h.astype(np.float64) - h.max(axis=1, keepdims=True))
    ref /= ref.sum(axis=1, keepdims=True)
    err_k = float(np.max(np.abs(cp.asnumpy(y) - ref) / ref))
    err_c = float(np.max(np.abs(cp.asnumpy(cupy_softmax(x)) - ref) / ref))
    tk, tc = [], []
    for _ in range(rounds):
        tk.append(timed(lambda: k[rows, BLOCK](x.ravel(), y.ravel(), cols)))
        tc.append(timed(lambda: cupy_softmax(x)))
    for name, t, err in (("coop_numba_fused", tk, err_k), ("cupy_4ops", tc, err_c)):
        t.sort()
        print(f"RESULT op=softmax_py impl={name} cols={cols} rows={rows} min_ms={t[0]*1e3:.4f} "
              f"med_ms={t[len(t)//2]*1e3:.4f} rate={n*8e-9/t[0]:.3f} unit=GB/s maxrelerr={err:.2e} "
              f"ok={int(err < 1e-5)} make_s={t_make:.3f} first_call_s={t_first:.3f}", flush=True)
