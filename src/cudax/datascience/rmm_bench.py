# rmm_bench.py: RMM memory resources on the GB10.
#  1. allocation micro-benchmark: 2000 allocate/free pairs of 64 KiB..64 MiB per resource
#  2. a cuDF workload (groupby + merge + sort on 10M rows) under each resource
#  3. small-query latency of cuVS CAGRA (one query per call) under each resource
#   python rmm_bench.py [--rounds 5]
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dsbench import timed, emit, stats, header, probe

ap = argparse.ArgumentParser()
ap.add_argument("--rounds", type=int, default=5)
ap.add_argument("--rows", type=int, default=10_000_000)
args = ap.parse_args()
header("rmm_bench"); probe()

import rmm, cupy as cp
from rmm.allocators.cupy import rmm_cupy_allocator
cp.cuda.set_allocator(rmm_cupy_allocator)

GiB = 1 << 30
def resources():
    yield "cuda", lambda: rmm.mr.CudaMemoryResource()
    yield "pool", lambda: rmm.mr.PoolMemoryResource(rmm.mr.CudaMemoryResource(), initial_pool_size=4 * GiB,
                                                    maximum_pool_size=8 * GiB)
    yield "async", lambda: rmm.mr.CudaAsyncMemoryResource()
    yield "managed", lambda: rmm.mr.ManagedMemoryResource()
    yield "managed+pool", lambda: rmm.mr.PoolMemoryResource(rmm.mr.ManagedMemoryResource(),
                                                            initial_pool_size=4 * GiB, maximum_pool_size=8 * GiB)
    yield "system", lambda: rmm.mr.SystemMemoryResource()

def alloc_loop():
    rng = np.random.default_rng(0)
    sizes = (1 << rng.integers(16, 27, 2000)).tolist()
    live = []
    for i, s in enumerate(sizes):
        live.append(rmm.DeviceBuffer(size=s))
        if len(live) > 8:
            live.pop(0)
    return len(sizes)

def df_work():
    import cudf
    rng = cp.random.default_rng(1)
    n = args.rows
    df = cudf.DataFrame({"key": rng.integers(0, n // 100, n), "a": rng.random(n), "b": rng.random(n)})
    dim = cudf.DataFrame({"key": cp.arange(n // 100), "w": rng.random(n // 100)})
    g = df.groupby("key").agg({"a": "sum", "b": "max"})
    j = df.merge(dim, on="key")
    s = j.sort_values(["key", "a"])
    return len(g) + len(s)

from cuvs.neighbors import cagra
Xc = cp.random.default_rng(2).standard_normal((200_000, 64), dtype=cp.float32)

results = {}
for rnd in range(args.rounds):
    for name, mk in resources():
        try:
            mr = mk()
        except Exception as e:
            emit(kind="skip", mr=name, error=str(e)[:200]); continue
        rmm.mr.set_current_device_resource(mr)
        try:
            ta, _ = timed(alloc_loop, sync=True)
            tw, chk = timed(df_work, sync=True)
            idx = cagra.build(cagra.IndexParams(graph_degree=32), Xc)
            sp = cagra.SearchParams(itopk_size=64)
            lat = []
            for i in range(100):
                qi = Xc[i:i + 1]
                t, _ = timed(lambda: cagra.search(sp, idx, qi, 10), sync=True); lat.append(t)
            del idx
            r = results.setdefault(name, dict(alloc=[], df=[], lat=[]))
            r["alloc"].append(ta); r["df"].append(tw); r["lat"].append(float(np.median(lat)))
        except Exception as e:
            emit(kind="fail", mr=name, error=str(e)[:300])
        rmm.mr.set_current_device_resource(rmm.mr.CudaMemoryResource())
        del mr
        cp.get_default_memory_pool().free_all_blocks() if hasattr(cp, "get_default_memory_pool") else None

for name, r in results.items():
    emit(kind="rmm", mr=name, alloc_us_per_pair_min=min(r["alloc"]) / 2000 * 1e6,
         df_s_min=min(r["df"]), df_s_med=float(np.median(r["df"])),
         cagra1_us_min=min(r["lat"]) * 1e6, cagra1_us_med=float(np.median(r["lat"])) * 1e6, rounds=len(r["df"]))
