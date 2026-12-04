import cupy as cp, numpy as np
res = []
try:
    import cudf; df = cudf.DataFrame({"k": cp.arange(1024) % 8, "v": cp.ones(1024)}); g = df.groupby("k").v.sum()
    res.append(("cuDF", float(g.sum()) == 1024 and len(g) == 8, cudf.__version__, "groupby-sum 1024 rows"))
except Exception as e: res.append(("cuDF", False, "-", repr(e)[:120]))
try:
    import cuml; from cuml.cluster import KMeans
    X = cp.concatenate([cp.random.randn(512, 2) + 10, cp.random.randn(512, 2) - 10]).astype(cp.float32)
    km = KMeans(n_clusters=2, random_state=0).fit(X); c = cp.sort(cp.asarray(km.cluster_centers_)[:, 0])
    res.append(("cuML", abs(float(c[0]) + 10) < 0.5 and abs(float(c[1]) - 10) < 0.5, cuml.__version__, "KMeans k=2 on 1024 pts"))
except Exception as e: res.append(("cuML", False, "-", repr(e)[:120]))
try:
    import cugraph, cudf
    src = cp.arange(1024, dtype=cp.int32); dst = (src + 1) % 1024
    G = cugraph.Graph(directed=True); G.from_cudf_edgelist(cudf.DataFrame({"s": src, "d": dst}), source="s", destination="d")
    pr = cugraph.pagerank(G); ok = abs(float(pr.pagerank.sum()) - 1) < 1e-4 and abs(float(pr.pagerank.max()) - 1/1024) < 1e-5
    res.append(("cuGraph", ok, cugraph.__version__, "pagerank on 1024-cycle"))
except Exception as e: res.append(("cuGraph", False, "-", repr(e)[:120]))
try:
    import cuvs; from cuvs.neighbors import brute_force, cagra
    X = cp.random.rand(1024, 16, dtype=cp.float32); idx = brute_force.build(X); d, i = brute_force.search(idx, X[:10], 1)
    ci = cagra.build(cagra.IndexParams(graph_degree=16, intermediate_graph_degree=32), X); d2, i2 = cagra.search(cagra.SearchParams(), ci, X[:10], 1)
    ok = bool((cp.asarray(i)[:, 0] == cp.arange(10)).all()) and int((cp.asarray(i2)[:, 0] == cp.arange(10)).sum()) >= 9
    res.append(("cuVS", ok, cuvs.__version__, "brute-force + CAGRA self-query 1024x16"))
except Exception as e: res.append(("cuVS", False, "-", repr(e)[:120]))
try:
    import cucim; from cucim.skimage.filters import gaussian
    im = cp.zeros((64, 64), cp.float32); im[32, 32] = 1; g = gaussian(im, sigma=2)
    res.append(("cuCIM", abs(float(g.sum()) - 1) < 1e-3, cucim.__version__, "gaussian blur 64x64"))
except Exception as e: res.append(("cuCIM", False, "-", repr(e)[:120]))
try:
    import cuspatial, geopandas as gpd; from shapely.geometry import Point
    s = cuspatial.GeoSeries(gpd.GeoSeries([Point(0, 0), Point(3, 4)])); d = cuspatial.pairwise_point_distance(s[:1], s[1:])
    res.append(("cuSpatial", abs(float(d.iloc[0]) - 5) < 1e-9, cuspatial.__version__, "point distance"))
except Exception as e: res.append(("cuSpatial", False, "-", "not published for CUDA 13 (cuspatial-cu13 is a 0.0.0a0 placeholder): " + repr(e)[:80]))
try:
    import nx_cugraph, networkx as nx
    G = nx.cycle_graph(1024); pr = nx.pagerank(G, backend="cugraph")
    res.append(("nx-cugraph", abs(sum(pr.values()) - 1) < 1e-4, nx_cugraph.__version__, "networkx pagerank backend=cugraph"))
except Exception as e: res.append(("nx-cugraph", False, "-", repr(e)[:120]))
try:
    import kvikio, os, tempfile; a = cp.arange(1024, dtype=cp.float32); fn = tempfile.mktemp()
    with kvikio.CuFile(fn, "w") as f: f.write(a)
    b = cp.empty_like(a)
    with kvikio.CuFile(fn, "r") as f: f.read(b)
    os.remove(fn); res.append(("KvikIO", bool((a == b).all()), kvikio.__version__, "cuFile write/read 4 KiB"))
except Exception as e: res.append(("KvikIO", False, "-", repr(e)[:120]))
for n, ok, v, d in res: print(n, "PASS" if ok else "FAIL", v, d)
