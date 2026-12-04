# ml_bench.py: cuML vs scikit-learn (and umap-learn) on synthetic data.
#   python ml_bench.py --libs cuml,sklearn --tasks kmeans,pca,rf,knn,umap [--rounds 5]
#   python -m cuml.accel ml_bench.py --libs sklearn --tag accel   (zero-code-change mode)
# Fit times only (data already in host memory for sklearn, in device memory for cuML).
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dsbench import timed, emit, stats, header, probe

ap = argparse.ArgumentParser()
ap.add_argument("--libs", default="cuml,sklearn")
ap.add_argument("--tasks", default="kmeans,pca,rf,knn,umap")
ap.add_argument("--rounds", type=int, default=5)
ap.add_argument("--kmeans_n", default="1e5,1e6,4e6")
ap.add_argument("--tag", default="")
args = ap.parse_args()
libs = args.libs.split(",")
header("ml_bench" + args.tag)
probe()

import cupy as cp
from sklearn.datasets import make_blobs, make_classification

def lname(l):
    return l + ("+" + args.tag if args.tag else "")

def run(task, size, variants, check):
    """variants: dict lib -> zero-arg callable; rounds interleaved across libraries."""
    ts = {l: [] for l in variants}
    outs = {}
    for r in range(args.rounds):
        for l, f in variants.items():
            t, outs[l] = timed(f, sync=True)
            ts[l].append(t)
    for l in variants:
        emit(kind="ml", task=task, lib=lname(l), size=size, times=ts[l], check=check(outs[l]), **stats(ts[l]))

tasks = args.tasks.split(",")

if "kmeans" in tasks:
    d, k = 32, 64
    for n in [int(float(x)) for x in args.kmeans_n.split(",")]:
        X, _ = make_blobs(n_samples=n, n_features=d, centers=k, cluster_std=4.0, random_state=0)
        X = X.astype(np.float32)
        init = X[np.random.default_rng(0).choice(n, k, replace=False)]
        V = {}
        if "cuml" in libs:
            from cuml.cluster import KMeans as CK
            Xg, ig = cp.asarray(X), cp.asarray(init)
            V["cuml"] = lambda: CK(n_clusters=k, init=ig, n_init=1, max_iter=20, tol=1e-12).fit(Xg)
        if "sklearn" in libs:
            from sklearn.cluster import KMeans as SK
            V["sklearn"] = lambda: SK(n_clusters=k, init=init, n_init=1, max_iter=20, tol=1e-12,
                                      algorithm="lloyd").fit(X)
        run("kmeans", n, V, lambda m: [float(m.inertia_) / n, int(m.n_iter_)])

if "pca" in tasks:
    n, d, c = 1_000_000, 128, 16
    rng = np.random.default_rng(1)
    X = (rng.standard_normal((n, 32)) @ rng.standard_normal((32, d)) + 0.1 * rng.standard_normal((n, d))).astype(np.float32)
    V = {}
    if "cuml" in libs:
        from cuml.decomposition import PCA as CP
        Xg = cp.asarray(X)
        V["cuml"] = lambda: CP(n_components=c, svd_solver="full").fit(Xg)
    if "sklearn" in libs:
        from sklearn.decomposition import PCA as SP
        V["sklearn"] = lambda: SP(n_components=c, svd_solver="covariance_eigh").fit(X)
    run("pca", n, V, lambda m: float(cp.asnumpy(cp.asarray(m.explained_variance_ratio_)).sum()))

if "rf" in tasks:
    n, d = 200_000, 32
    X, y = make_classification(n_samples=n + 50_000, n_features=d, n_informative=16, n_redundant=4,
                               n_classes=2, random_state=2)
    X = X.astype(np.float32); y = y.astype(np.int32)
    Xtr, ytr, Xte, yte = X[:n], y[:n], X[n:], y[n:]
    V = {}
    if "cuml" in libs:
        from cuml.ensemble import RandomForestClassifier as CRF
        Xg, yg, Xtg = cp.asarray(Xtr), cp.asarray(ytr), cp.asarray(Xte)
        V["cuml"] = lambda: CRF(n_estimators=100, max_depth=16, max_features="sqrt", random_state=0).fit(Xg, yg)
    if "sklearn" in libs:
        from sklearn.ensemble import RandomForestClassifier as SRF
        V["sklearn"] = lambda: SRF(n_estimators=100, max_depth=16, max_features="sqrt", n_jobs=20,
                                   random_state=0).fit(Xtr, ytr)
    def acc(m):
        on_gpu = type(m).__module__.startswith("cuml")
        p = m.predict(Xtg if on_gpu else Xte)
        return float((cp.asnumpy(cp.asarray(p)).ravel() == yte).mean())
    run("rf", n, V, acc)

if "knn" in tasks:
    n, d, q, k = 500_000, 64, 10_000, 10
    rng = np.random.default_rng(3)
    X = rng.standard_normal((n, d)).astype(np.float32)
    Q = rng.standard_normal((q, d)).astype(np.float32)
    V = {}
    if "cuml" in libs:
        from cuml.neighbors import NearestNeighbors as CNN
        Xg, Qg = cp.asarray(X), cp.asarray(Q)
        V["cuml"] = lambda: CNN(n_neighbors=k, algorithm="brute").fit(Xg).kneighbors(Qg)[1]
    if "sklearn" in libs:
        from sklearn.neighbors import NearestNeighbors as SNN
        V["sklearn"] = lambda: SNN(n_neighbors=k, algorithm="brute", n_jobs=20).fit(X).kneighbors(Q)[1]
    ref = {}
    def chk(I):
        I = np.sort(cp.asnumpy(cp.asarray(I)), axis=1)
        if "I" not in ref:
            ref["I"] = I
        return float((I == ref["I"]).mean())
    run("knn", n, V, chk)

if "umap" in tasks:
    n, d = 30_000, 32
    X, lab = make_blobs(n_samples=n, n_features=d, centers=10, cluster_std=2.0, random_state=4)
    X = X.astype(np.float32)
    from sklearn.manifold import trustworthiness
    sub = np.random.default_rng(5).choice(n, 5000, replace=False)
    V = {}
    if "cuml" in libs:
        from cuml.manifold import UMAP as CU
        Xg = cp.asarray(X)
        V["cuml"] = lambda: CU(n_neighbors=15, n_components=2).fit_transform(Xg)
    if "sklearn" in libs:   # the CPU reference is umap-learn (numba, parallel)
        import umap
        umap.UMAP(n_neighbors=15, n_components=2, n_jobs=20).fit_transform(X[:2000])  # numba JIT warm-up
        V["umap-learn"] = lambda: umap.UMAP(n_neighbors=15, n_components=2, n_jobs=20).fit_transform(X)
    run("umap", n, V, lambda Y: float(trustworthiness(X[sub], cp.asnumpy(cp.asarray(Y))[sub], n_neighbors=15)))
