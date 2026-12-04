# kdtree_cpu.py: SciPy cKDTree on the Arm CPU, the conventional baseline for the cuBQL point queries.
# Same point sets as cubql_bench (mix64 stream), float32 points, 20 worker threads.
# usage: python kdtree_cpu.py N Q K [rounds]
import sys, time, json, os
import numpy as np
from scipy.spatial import cKDTree

M = np.uint64(0xFFFFFFFFFFFFFFFF)


def mix64(x):
    x = (x + np.uint64(0x9e3779b97f4a7c15)) & M
    x = ((x ^ (x >> np.uint64(30))) * np.uint64(0xbf58476d1ce4e5b9)) & M
    x = ((x ^ (x >> np.uint64(27))) * np.uint64(0x94d049bb133111eb)) & M
    return x ^ (x >> np.uint64(31))


def urand(i):
    return ((mix64(i) >> np.uint64(40)).astype(np.float32) * np.float32(1.0 / 16777216.0))


N, Q, K = map(int, sys.argv[1:4]); R = int(sys.argv[4]) if len(sys.argv) > 4 else 5
with np.errstate(over="ignore"):
    i = np.arange(3 * N, dtype=np.uint64); data = urand(i).reshape(N, 3)
    j = np.arange(3 * Q, dtype=np.uint64) | np.uint64(1 << 40); qs = urand(j).reshape(Q, 3)
for r in range(R):
    t0 = time.perf_counter(); T = cKDTree(data); t1 = time.perf_counter()
    d, _ = T.query(qs, k=K, workers=20); t2 = time.perf_counter()
    dk = d if K == 1 else d[:, -1]
    print(json.dumps(dict(bench="points", dev="cpu-kdtree", threads=20, N=N, Q=Q, K=K, round=r,
                          build_s=t1 - t0, query_s=t2 - t1, mean_dist=float(dk.mean()),
                          load=os.getloadavg()[0])), flush=True)
