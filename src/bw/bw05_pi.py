# bw05_pi.py : the midpoint rule for pi = integral_0^1 4/(1+x^2) dx of
# src/bench/pi.cpp, written as a tile reduction in cuTile.
# Each tile block owns PER = TILE * STEPS consecutive points: it keeps a
# (1, TILE) accumulator, adds STEPS tiles of 4/(1+x^2), reduces the accumulator
# to one number and stores it.  The host adds the per-block partial sums, as
# the CUDA version adds its per-thread chunk sums.
# Usage: python bw05_pi.py [log2 n = 29]
import math
import sys

import cuda.tile as ct
import torch

from bw05_common import header, report, time_gpu

ConstInt = ct.Constant[int]


@ct.kernel
def pi_kernel(out, h, TILE: ConstInt, STEPS: ConstInt):
    bid = ct.bid(0)
    dt = out.dtype
    base = bid * (TILE * STEPS)
    lane = ct.reshape(ct.arange(TILE, dtype=ct.int64), (1, TILE))
    acc = ct.full((1, TILE), 0, dtype=dt)
    for j in range(STEPS):
        i = lane + (base + j * TILE)
        x = (ct.astype(i, dt) + 0.5) * h
        acc += 4.0 / (1.0 + x * x)
    ct.store(out, index=(bid,), tile=ct.sum(acc, axis=1))


def run(n, dtype, TILE, STEPS, tag):
    per = TILE * STEPS
    nblk = n // per
    out = torch.empty(nblk, device="cuda", dtype=dtype)
    h = 1.0 / n
    stream = torch.cuda.current_stream()
    grid = (nblk, 1, 1)
    k = lambda: ct.launch(stream, grid, pi_kernel, (out, h, TILE, STEPS))  # noqa: E731
    k()
    torch.cuda.synchronize()
    pi = float(out.double().sum().item()) * h
    t = time_gpu(k, reps=10)
    # as in pi.cpp: kernel + copy of the partial sums to the host (+ host sum)
    def full():
        k()
        return out.cpu().double().sum().item()
    full()
    import time
    best = 1e300
    for _ in range(5):
        t0 = time.perf_counter()
        full()
        best = min(best, time.perf_counter() - t0)
    report("pi", f"cutile_{tag}_T{TILE}_S{STEPS}", n, t, float(n), "points", f"{pi:.15f}",
           err=f"{pi - math.pi:.3e}", with_copy_s=f"{best:.6e}", blocks=nblk)


def main():
    lg = int(sys.argv[1]) if len(sys.argv) > 1 else 29
    n = 1 << lg
    header(f"pi n=2^{lg}")
    for TILE, STEPS in ((256, 64), (1024, 16), (1024, 64), (4096, 16)):
        if TILE * STEPS <= n:
            run(n, torch.float64, TILE, STEPS, "fp64")
    for TILE, STEPS in ((1024, 16), (1024, 64)):
        if TILE * STEPS <= n:
            run(n, torch.float32, TILE, STEPS, "fp32")


if __name__ == "__main__":
    main()
