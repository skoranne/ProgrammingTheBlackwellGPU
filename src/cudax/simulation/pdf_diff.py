# pdf_diff.py : how far apart are the float32 histograms of Warp GPU, Warp CPU and numpy, and the float64 one?
# Counts the pairs that land in a different bin (half the L1 distance of two histograms).
import numpy as np, warp as wp
import warp_pdf_nbody as W
wp.init()
for n in (4096, 8192):
    p = W.atoms(n)
    _, hg = W.pdf_warp(p, "cuda:0", 64, 1)
    _, ht = W.pdf_warp_tile(p, 1)
    _, hc = W.pdf_warp(p, "cpu", 1, 1)
    _, hn = W.pdf_numpy(p, 1)
    _, h64 = W.pdf_numpy(p.astype(np.float64), 1)
    pairs = n * (n - 1) // 2
    d = lambda a, b: int(np.abs(a - b).sum() // 2)
    print(f"pdfdiff n={n} pairs={pairs} moved(gpu,tile)={d(hg, ht)} moved(gpu,cpu)={d(hg, hc)} "
          f"moved(gpu,numpy32)={d(hg, hn)} moved(gpu,fp64)={d(hg, h64)} moved(cpu,fp64)={d(hc, h64)} "
          f"moved(numpy32,fp64)={d(hn, h64)}", flush=True)
