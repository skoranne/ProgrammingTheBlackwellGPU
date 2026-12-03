# bw05_triad.py : the STREAM triad a = b + s*c of src/bench/triad.cpp in cuTile.
# One tile block loads one tile of b and one of c, computes, stores one tile of
# a.  FP64 as in the book's CUDA version (n = 2^25 elements, 24 bytes each).
# Usage: python bw05_triad.py [log2 n = 25] [tile sizes, comma separated]
import sys

import cuda.tile as ct
import torch

from bw05_common import header, report, time_gpu

ConstInt = ct.Constant[int]


@ct.kernel
def triad_kernel(a, b, c, s, TILE: ConstInt):
    bid = ct.bid(0)
    tb = ct.load(b, index=(bid,), shape=(TILE,))
    tc = ct.load(c, index=(bid,), shape=(TILE,))
    ct.store(a, index=(bid,), tile=tb + s * tc)


@ct.kernel
def triad_persistent(a, b, c, s, TILE: ConstInt):
    """Grid-stride version: a fixed number of tile blocks walk over the tiles."""
    ntiles = ct.num_tiles(a, axis=0, shape=(TILE,))
    for t in range(ct.bid(0), ntiles, ct.num_blocks(0)):
        tb = ct.load(b, index=(t,), shape=(TILE,))
        tc = ct.load(c, index=(t,), shape=(TILE,))
        ct.store(a, index=(t,), tile=tb + s * tc)


def main():
    lg = int(sys.argv[1]) if len(sys.argv) > 1 else 25
    tiles = [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [256, 1024, 4096, 16384]
    n = 1 << lg
    header(f"triad n=2^{lg}")
    i = torch.arange(n, device="cuda", dtype=torch.int64)
    b = (i & 1023).to(torch.float64)
    c = ((i >> 3) & 255).to(torch.float64)
    a = torch.zeros(n, device="cuda", dtype=torch.float64)
    s = 3.0
    ref = b + s * c
    stream = torch.cuda.current_stream()
    for T in tiles:
        grid = (n // T, 1, 1)
        f = lambda: ct.launch(stream, grid, triad_kernel, (a, b, c, s, T))  # noqa: E731
        f()
        torch.cuda.synchronize()
        ok = bool(torch.equal(a, ref))
        t = time_gpu(f, reps=20)
        report("triad", f"cutile_T{T}", n, t, 24.0 * n, "bytes", ok)
        a.zero_()
    # persistent form, 48 SMs x k blocks
    for T in (1024, 4096):
        for k in (4, 16):
            grid = (48 * k, 1, 1)
            f = lambda: ct.launch(stream, grid, triad_persistent, (a, b, c, s, T))  # noqa: E731
            f()
            torch.cuda.synchronize()
            ok = bool(torch.equal(a, ref))
            t = time_gpu(f, reps=20)
            report("triad", f"cutile_persist_T{T}_g{48 * k}", n, t, 24.0 * n, "bytes", ok)
            a.zero_()
    # the same operation through PyTorch (two kernels: s*c, then +) and torch.add(alpha=)
    f = lambda: torch.add(b, c, alpha=s, out=a)  # noqa: E731
    t = time_gpu(f, reps=20)
    report("triad", "torch_add_alpha", n, t, 24.0 * n, "bytes", bool(torch.equal(a, ref)))


if __name__ == "__main__":
    main()
