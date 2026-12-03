# bw05_prof.py : a short program for Nsight Systems / Nsight Compute: the
# cuTile FP16 matmul (128x128x64 tiles, n = 4096) launched `reps` times in the
# plain and in the grouped block order,
# cuBLAS for the same product, and the cuTile Gold kernel (n = 10, TA = 64).
# Usage: python bw05_prof.py [reps = 3] [what = mm,gold]
import sys

import cuda.tile as ct
import numpy as np
import torch

import bw05_gold as G
from bw05_matmul import cutile_mm


def main():
    reps = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    what = sys.argv[2].split(",") if len(sys.argv) > 2 else ["mm", "gold"]
    if "mm" in what:
        n = 4096
        A = (torch.rand(n, n, device="cuda") - 0.5).half()
        B = (torch.rand(n, n, device="cuda") - 0.5).half()
        C = torch.empty_like(A)
        for _ in range(reps):
            cutile_mm(A, B, C, 128, 128, 64, 0)
        for _ in range(reps):
            cutile_mm(A, B, C, 128, 128, 64, 0, 8)    # grouped block order
        for _ in range(reps):
            torch.matmul(A, B, out=C)
        torch.cuda.synchronize()
    if "gold" in what:
        Dh, P = G.gold_family(10)
        D = torch.from_numpy(Dh.view(np.int64)).cuda().view(torch.uint64)
        tot = torch.zeros(5, dtype=torch.uint64, device="cuda")
        grid = ((P["K"] + 63) // 64, P["K"], 1)
        for _ in range(reps):
            tot.zero_()
            ct.launch(torch.cuda.current_stream(), grid, G.gold_kernel,
                      (D, tot, P["N"], P["K"], P["t"], P["lastmask"], 64, P["W"]))
        print("gold counts", tot.cpu().tolist())
    torch.cuda.synchronize()


if __name__ == "__main__":
    main()
