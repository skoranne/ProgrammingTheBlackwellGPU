# df_ops.py: dataframe operations on a synthetic table, pandas vs cuDF.
#   python df_ops.py --lib pandas|cudf --rows 1e6,1e7 [--rounds 5]
#   python -m cudf.pandas df_ops.py --lib pandas ...     (pandas accelerator mode)
# The table has n rows: key (int64, n/100 distinct values), a (float64 normal),
# b (int32 in [0,1000)), c (float64 uniform) and s (string, 10,000 distinct values).
import argparse, sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dsbench import timed, emit, stats, header, probe

ap = argparse.ArgumentParser()
ap.add_argument("--lib", default="pandas")
ap.add_argument("--rows", default="1e6")
ap.add_argument("--rounds", type=int, default=5)
ap.add_argument("--tag", default="")
args = ap.parse_args()

if args.lib == "cudf":
    import cudf as xd
    import cupy as xp
    gpu = True
else:
    import pandas as xd
    xp = np
    # under `python -m cudf.pandas` the pandas module is the proxy; synchronize anyway
    gpu = "cudf.pandas" in sys.modules
lib = args.lib + ("+cudf.pandas" if (args.lib == "pandas" and gpu) else "")
header("df_ops:" + lib)
probe()

def make(n, seed=1):
    rng = np.random.default_rng(seed)
    ng = max(n // 100, 10)
    key = rng.integers(0, ng, n, dtype=np.int64)
    cols = dict(key=key, a=rng.standard_normal(n),
                b=rng.integers(0, 1000, n, dtype=np.int32), c=rng.random(n))
    cats = xd.Series([f"item_{i:05d}" for i in range(10000)])
    df = xd.DataFrame(cols)
    df["s"] = cats.take(xp.asarray(key % 10000)).reset_index(drop=True)
    dim = xd.DataFrame(dict(key=np.arange(ng, dtype=np.int64), w=rng.random(ng)))
    return df, dim

OPS = {
    "groupby": lambda df, dim: df.groupby("key").agg(sa=("a", "sum"), mb=("b", "mean"), xc=("c", "max")),
    "join":    lambda df, dim: df.merge(dim, on="key", how="inner"),
    "sort":    lambda df, dim: df.sort_values(["key", "a"]),
    "filter":  lambda df, dim: df[(df["a"] > 0) & (df["b"] < 500)],
    "arith":   lambda df, dim: float((df["a"] * df["c"] + df["b"]).sum()),
    "string":  lambda df, dim: int(df["s"].str.contains("77").sum()) + int(df["s"].str.len().sum()),
}

for nr in [int(float(x)) for x in args.rows.split(",")]:
    t, (df, dim) = timed(lambda: make(nr), sync=gpu)
    emit(kind="make", lib=lib, rows=nr, seconds=t)
    ts = {k: [] for k in OPS}
    chk = {}
    for r in range(args.rounds):
        for k, f in OPS.items():
            t, out = timed(lambda: f(df, dim), sync=gpu)
            ts[k].append(t)
            chk[k] = out if isinstance(out, (int, float)) else len(out)
    for k in OPS:
        emit(kind="op", lib=lib, rows=nr, op=k, check=chk[k], times=ts[k], **stats(ts[k]))
    del df, dim
