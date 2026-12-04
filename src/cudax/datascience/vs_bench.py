# vs_bench.py: approximate nearest-neighbour search, cuVS (brute force, IVF-PQ, CAGRA) on the GPU
# against faiss-cpu (flat, IVF-PQ) and hnswlib on the Arm CPU.  Recall@10 vs queries per second.
#   python vs_bench.py --n 1000000 --d 128 --q 10000 [--rounds 5] [--parts gpu,faiss,hnsw]
# Data: synthetic "embeddings": 1000 Gaussian cluster centres plus a rank-32 random component and
# small isotropic noise, float32; queries are drawn from the same distribution (not in the dataset).
import argparse, os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dsbench import timed, emit, stats, header, probe

ap = argparse.ArgumentParser()
ap.add_argument("--n", type=int, default=1_000_000)
ap.add_argument("--d", type=int, default=128)
ap.add_argument("--q", type=int, default=10_000)
ap.add_argument("--k", type=int, default=10)
ap.add_argument("--rounds", type=int, default=5)
ap.add_argument("--parts", default="gpu,faiss,hnsw")
ap.add_argument("--threads", type=int, default=20)
args = ap.parse_args()
parts = args.parts.split(",")
header("vs_bench"); probe()
n, d, q, k = args.n, args.d, args.q, args.k

def make(m, seed):
    rng = np.random.default_rng(seed)
    C = np.random.default_rng(100).standard_normal((1000, d)).astype(np.float32)
    A = np.random.default_rng(101).standard_normal((32, d)).astype(np.float32) / np.sqrt(32)
    lab = rng.integers(0, 1000, m)
    X = C[lab] + rng.standard_normal((m, 32)).astype(np.float32) @ A + 0.05 * rng.standard_normal((m, d)).astype(np.float32)
    return X.astype(np.float32)

X = make(n, 1); Q = make(q, 2)
emit(kind="data", n=n, d=d, q=q, k=k)

import cupy as cp
from cuvs.neighbors import brute_force, ivf_pq, cagra, refine
Xg, Qg = cp.asarray(X), cp.asarray(Q)

# ground truth: exact search on the GPU
bf = brute_force.build(Xg, metric="sqeuclidean")
_, I = brute_force.search(bf, Qg, k)
GT = cp.asnumpy(cp.asarray(I))

def recall(Ires):
    Ires = np.asarray(Ires)
    hit = sum(len(np.intersect1d(a, b)) for a, b in zip(Ires, GT))
    return hit / GT.size

def search_bench(lib, param, f, nq=q):
    ts, out = [], None
    for _ in range(args.rounds):
        t, out = timed(f, sync=True); ts.append(t)
    I = out if isinstance(out, np.ndarray) else cp.asnumpy(cp.asarray(out))
    emit(kind="search", lib=lib, param=param, recall=recall(I), qps=nq / min(ts), times=ts, **stats(ts))

def build_bench(lib, f, rounds):
    ts, idx = [], None
    for _ in range(rounds):
        idx = None
        t, idx = timed(f, sync=True); ts.append(t)
    emit(kind="build", lib=lib, times=ts, **stats(ts))
    return idx

if "gpu" in parts:
    build_bench("cuvs-bruteforce", lambda: brute_force.build(Xg, metric="sqeuclidean"), args.rounds)
    search_bench("cuvs-bruteforce", "exact", lambda: brute_force.search(bf, Qg, k)[1])

    pq = build_bench("cuvs-ivfpq", lambda: ivf_pq.build(
        ivf_pq.IndexParams(n_lists=1024, pq_dim=64, pq_bits=8, metric="sqeuclidean"), Xg), args.rounds)
    for npb in [8, 16, 32, 64, 128]:
        sp = ivf_pq.SearchParams(n_probes=npb)
        search_bench("cuvs-ivfpq", npb, lambda: ivf_pq.search(sp, pq, Qg, k)[1])
        def pq_refine():
            _, cand = ivf_pq.search(sp, pq, Qg, 4 * k)
            return refine(Xg, Qg, cand, k=k, metric="sqeuclidean")[1]
        search_bench("cuvs-ivfpq+refine4", npb, pq_refine)

    cg = build_bench("cuvs-cagra", lambda: cagra.build(
        cagra.IndexParams(graph_degree=32, intermediate_graph_degree=64, metric="sqeuclidean"), Xg), args.rounds)
    for it in [16, 32, 64, 128, 256]:
        sp = cagra.SearchParams(itopk_size=it)
        search_bench("cuvs-cagra", it, lambda: cagra.search(sp, cg, Qg, k)[1])
    # one query at a time (latency)
    sp = cagra.SearchParams(itopk_size=64)
    lat = []
    for i in range(200):
        qi = Qg[i:i + 1]
        t, _ = timed(lambda: cagra.search(sp, cg, qi, k), sync=True); lat.append(t)
    emit(kind="latency", lib="cuvs-cagra", param=64, us_min=min(lat) * 1e6, us_med=float(np.median(lat)) * 1e6)
    del pq, cg

if "faiss" in parts:
    import faiss
    faiss.omp_set_num_threads(args.threads)
    fl = faiss.IndexFlatL2(d); fl.add(X)
    search_bench("faiss-flat", "exact", lambda: fl.search(Q, k)[1])
    def build_ivfpq():
        quant = faiss.IndexFlatL2(d)
        ix = faiss.IndexIVFPQ(quant, d, 1024, 64, 8)
        ix.train(X[np.random.default_rng(3).choice(n, min(n, 100_000), replace=False)]); ix.add(X)
        return ix
    fpq = build_bench("faiss-ivfpq", build_ivfpq, 1)
    for npb in [8, 16, 32, 64, 128]:
        fpq.nprobe = npb
        search_bench("faiss-ivfpq", npb, lambda: fpq.search(Q, k)[1])
    del fl, fpq

if "hnsw" in parts:
    import hnswlib
    def build_hnsw():
        h = hnswlib.Index(space="l2", dim=d)
        h.init_index(max_elements=n, ef_construction=200, M=16, random_seed=1)
        h.add_items(X, np.arange(n), num_threads=args.threads)
        return h
    h = build_bench("hnswlib", build_hnsw, 1)
    for ef in [16, 32, 64, 128, 256]:
        h.set_ef(ef)
        search_bench("hnswlib", ef, lambda: h.knn_query(Q, k=k, num_threads=args.threads)[0].astype(np.int64))
    h.set_ef(64)
    lat = []
    for i in range(200):
        qi = Q[i:i + 1]
        t, _ = timed(lambda: h.knn_query(qi, k=k, num_threads=1)); lat.append(t)
    emit(kind="latency", lib="hnswlib", param=64, us_min=min(lat) * 1e6, us_med=float(np.median(lat)) * 1e6)
