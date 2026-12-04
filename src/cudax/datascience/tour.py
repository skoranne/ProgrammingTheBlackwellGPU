# tour.py: one short use of each RAPIDS library, as shown in the data-science section.
import numpy as np, cupy as cp
import rmm
from rmm.allocators.cupy import rmm_cupy_allocator
# --- RMM: one pool for cuDF, cuML, cuGraph, cuVS and CuPy
rmm.mr.set_current_device_resource(rmm.mr.PoolMemoryResource(
    rmm.mr.CudaMemoryResource(), initial_pool_size=2 << 30))
cp.cuda.set_allocator(rmm_cupy_allocator)
# --- cuDF: a pandas-like dataframe in device memory
import cudf
n = 1_000_000
rng = cp.random.default_rng(0)
df = cudf.DataFrame({"key": rng.integers(0, 1000, n), "x": rng.random(n)})
g = df.groupby("key").agg({"x": ["sum", "max"]})
print(type(df["x"].values), len(g))            # cupy.ndarray, 1000
# --- cuML: scikit-learn estimators, inputs and outputs on the device
from cuml.cluster import KMeans
X = rng.standard_normal((n, 16), dtype=cp.float32)
km = KMeans(n_clusters=8, random_state=0).fit(X)
print(type(km.labels_), km.inertia_)
# --- cuGraph: a graph built from a cuDF edge list
import cugraph
el = cudf.DataFrame({"src": rng.integers(0, 10000, 100000), "dst": rng.integers(0, 10000, 100000)})
G = cugraph.Graph(directed=False)
G.from_cudf_edgelist(el, source="src", destination="dst")
pr = cugraph.pagerank(G)                       # a cuDF frame: vertex, pagerank
print(pr.sort_values("pagerank").tail(1))
# --- cuVS: build a CAGRA graph index, then search it
from cuvs.neighbors import cagra
idx = cagra.build(cagra.IndexParams(graph_degree=32), X)
D, I = cagra.search(cagra.SearchParams(itopk_size=64), idx, X[:5], 10)
print(cp.asarray(I)[:, 0])                     # each point finds itself first
# --- KvikIO: device buffer <-> file through the cuFile API
import kvikio
with kvikio.CuFile("/tmp/tour.bin", "w") as f:
    f.write(X)
Y = cp.empty_like(X)
with kvikio.CuFile("/tmp/tour.bin", "r") as f:
    f.read(Y)
print(bool((X == Y).all()))
