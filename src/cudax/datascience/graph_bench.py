# graph_bench.py: cuGraph vs NetworkX (and NetworkX with the nx-cugraph backend) on R-MAT graphs.
#   python graph_bench.py --scales 14,16,18,20,22 --nx_max 18 --louvain_nx_max 16 [--rounds 5]
# Graph: R-MAT (a,b,c) = (0.57,0.19,0.19), edge factor 16, generated on the GPU by
# cugraph.generators.rmat, symmetrized, self loops and duplicates removed; weights uniform (0,1].
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dsbench import timed, emit, stats, header, probe

ap = argparse.ArgumentParser()
ap.add_argument("--scales", default="14,16,18")
ap.add_argument("--nx_max", type=int, default=18)          # largest scale given to NetworkX (BFS, SSSP, PageRank)
ap.add_argument("--louvain_nx_max", type=int, default=16)  # largest scale for NetworkX Louvain
ap.add_argument("--rounds", type=int, default=5)
ap.add_argument("--nx_rounds", type=int, default=3)
ap.add_argument("--algos", default="pagerank,bfs,sssp,louvain")
args = ap.parse_args()
header("graph_bench"); probe()

import cupy as cp, cudf, cugraph
import networkx as nx
from cugraph.generators import rmat
algos = args.algos.split(",")

def build(scale, seed=7):
    el = rmat(scale, 16 * (1 << scale), a=0.57, b=0.19, c=0.19, seed=seed,
              clip_and_flip=False, scramble_vertex_ids=True, create_using=None)
    el = el.rename(columns={el.columns[0]: "src", el.columns[1]: "dst"})
    el = el[el["src"] != el["dst"]]
    lo = el[["src", "dst"]].min(axis=1); hi = el[["src", "dst"]].max(axis=1)
    el = cudf.DataFrame({"src": lo, "dst": hi}).drop_duplicates().reset_index(drop=True)
    rng = cp.random.default_rng(seed)
    el["w"] = (1.0 - rng.random(len(el))).astype(cp.float32)  # (0, 1]
    return el

for scale in [int(s) for s in args.scales.split(",")]:
    t_build, el = timed(lambda: build(scale), sync=True)
    m = len(el)
    G = cugraph.Graph(directed=False)
    t_g, _ = timed(lambda: G.from_cudf_edgelist(el, source="src", destination="dst", edge_attr="w"), sync=True)
    nv = G.number_of_vertices()
    # BFS / SSSP source: the highest-degree vertex (it lies in the giant component)
    deg = G.degree()
    src = int(deg.sort_values("degree", ascending=False)["vertex"].iloc[0])
    emit(kind="graph", scale=scale, n=nv, m_undirected=m, gen_s=t_build, build_s=t_g, source=src)

    Gnx = None
    if scale <= args.nx_max:
        pdf = el.to_pandas()
        t_nx, Gnx = timed(lambda: nx.from_pandas_edgelist(pdf, "src", "dst", edge_attr="w"))
        emit(kind="nxbuild", scale=scale, seconds=t_nx)

    def bench(algo, lib, f, check, rounds):
        ts, out = [], None
        for _ in range(rounds):
            t, out = timed(f, sync=True); ts.append(t)
        emit(kind="algo", algo=algo, lib=lib, scale=scale, nv=nv, m=m, times=ts, check=check(out), **stats(ts))

    if "pagerank" in algos:
        pr_ref = {}
        def c_pr(df):
            s = df.sort_values("pagerank", ascending=False)
            pr_ref["cu"] = s; return float(s["pagerank"].iloc[0])
        bench("pagerank", "cugraph", lambda: cugraph.pagerank(G, alpha=0.85, tol=1e-6, max_iter=100), c_pr, args.rounds)
        if Gnx is not None:
            bench("pagerank", "networkx", lambda: nx.pagerank(Gnx, alpha=0.85, tol=1e-6, max_iter=100, weight="w"),
                  lambda d: float(max(d.values())), args.nx_rounds)
            # NetworkX dispatching to nx-cugraph: first call includes the conversion to a GPU graph
            t1, _ = timed(lambda: nx.pagerank(Gnx, alpha=0.85, tol=1e-6, max_iter=100, weight="w", backend="cugraph"), sync=True)
            emit(kind="algo1", algo="pagerank", lib="nx-cugraph(first)", scale=scale, seconds=t1)
            bench("pagerank", "nx-cugraph", lambda: nx.pagerank(Gnx, alpha=0.85, tol=1e-6, max_iter=100, weight="w",
                                                                 backend="cugraph"),
                  lambda d: float(max(d.values())), args.rounds)

    if "bfs" in algos:
        bench("bfs", "cugraph", lambda: cugraph.bfs(G, start=src),
              lambda df: [int((df["distance"] < np.iinfo(np.int32).max).sum()), int(df["distance"][df["distance"] < np.iinfo(np.int32).max].max())],
              args.rounds)
        if Gnx is not None:
            bench("bfs", "networkx", lambda: nx.single_source_shortest_path_length(Gnx, src),
                  lambda d: [len(d), max(d.values())], args.nx_rounds)
            timed(lambda: nx.single_source_shortest_path_length(Gnx, src, backend="cugraph"), sync=True)
            bench("bfs", "nx-cugraph", lambda: nx.single_source_shortest_path_length(Gnx, src, backend="cugraph"),
                  lambda d: [len(d), max(d.values())], args.rounds)

    if "sssp" in algos:
        bench("sssp", "cugraph", lambda: cugraph.sssp(G, source=src),
              lambda df: float(df["distance"][df["distance"] < 3e38].max()), args.rounds)
        if Gnx is not None:
            bench("sssp", "networkx", lambda: nx.single_source_dijkstra_path_length(Gnx, src, weight="w"),
                  lambda d: float(max(d.values())), args.nx_rounds)

    if "louvain" in algos:
        bench("louvain", "cugraph", lambda: cugraph.louvain(G, resolution=1.0),
              lambda r: [float(r[1]), int(r[0]["partition"].nunique())], args.rounds)
        if Gnx is not None and scale <= args.louvain_nx_max:
            nxl = lambda: nx.community.louvain_communities(Gnx, weight="w", resolution=1.0, seed=1)
            bench("louvain", "networkx", nxl,
                  lambda c: [float(nx.community.modularity(Gnx, c, weight="w")), len(c)], args.nx_rounds)
    del G, el, Gnx
