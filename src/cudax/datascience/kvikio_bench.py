# kvikio_bench.py: file -> GPU memory with KvikIO (cuFile API; compatibility mode on the GB10)
# against plain POSIX read + cupy copy, cold (pages dropped with posix_fadvise) and warm page cache;
# then Parquet reading with cuDF vs pandas.
#   python kvikio_bench.py --dir <scratch dir> --gib 2 [--rounds 5]
import argparse, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dsbench import timed, emit, stats, header, probe

ap = argparse.ArgumentParser()
ap.add_argument("--dir", default=os.path.expanduser("~/cudax_bench/datascience/tmp"))
ap.add_argument("--gib", type=float, default=2.0)
ap.add_argument("--rounds", type=int, default=5)
args = ap.parse_args()
header("kvikio_bench"); probe()
os.makedirs(args.dir, exist_ok=True)

import cupy as cp, kvikio, kvikio.defaults, kvikio.cufile_driver as cfd
p = cfd.properties
emit(kind="gds", is_gds_available=bool(p.is_gds_available), allow_compat_mode=bool(p.allow_compat_mode),
     compat_mode=str(kvikio.defaults.get("compat_mode")), libcufile=list(cfd.libcufile_version()))

nbytes = int(args.gib * (1 << 30)) // 4 * 4
path = os.path.join(args.dir, "blob.bin")
a = cp.random.default_rng(0).random(nbytes // 4, dtype=cp.float32)

def drop(path):
    fd = os.open(path, os.O_RDONLY); os.fsync(fd)
    os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED); os.close(fd)

def kv_write():
    with kvikio.CuFile(path, "w") as f:
        return f.write(a)
def np_write():
    h = cp.asnumpy(a)
    with open(path, "wb") as f:
        f.write(memoryview(h))
    return h.nbytes

def kv_read():
    b = cp.empty_like(a)
    with kvikio.CuFile(path, "r") as f:
        f.read(b)
    return b
def posix_read():
    h = np.empty(nbytes // 4, dtype=np.float32)
    with open(path, "rb", buffering=0) as f:
        f.readinto(memoryview(h).cast("B"))
    return cp.asarray(h)

res = {}
for r in range(args.rounds):
    for name, f in [("posix-write", np_write), ("kvikio-write", kv_write)]:
        t, _ = timed(lambda: (f(), os.sync()), sync=True)
        res.setdefault(name, []).append(t)
    for nth in [1, 4, 8, 16]:
        kvikio.defaults.set("num_threads", nth)
        for warm in [False, True]:
            if not warm: drop(path)
            t, b = timed(kv_read, sync=True)
            assert bool((b[::1 << 20] == a[::1 << 20]).all())
            res.setdefault(f"kvikio-read-t{nth}-{'warm' if warm else 'cold'}", []).append(t)
    for warm in [False, True]:
        if not warm: drop(path)
        t, _ = timed(posix_read, sync=True)
        res.setdefault(f"posix-read-{'warm' if warm else 'cold'}", []).append(t)
for name, ts in res.items():
    emit(kind="io", op=name, bytes=nbytes, gbs_max=nbytes / min(ts) / 1e9, **stats(ts))
os.remove(path)
del a

# Parquet: 20M rows x 4 numeric columns, written once by pandas (snappy)
import pandas as pd, cudf
n = 20_000_000
rng = np.random.default_rng(1)
pdf = pd.DataFrame({"key": rng.integers(0, n // 100, n), "a": rng.standard_normal(n),
                    "b": rng.integers(0, 1000, n, dtype=np.int32), "c": rng.random(n)})
pq = os.path.join(args.dir, "t.parquet")
pdf.to_parquet(pq, compression="snappy", row_group_size=1_000_000)
emit(kind="parquet_file", rows=n, bytes=os.path.getsize(pq))
del pdf
pres = {}
for r in range(args.rounds):
    for lib, f in [("pandas", lambda: pd.read_parquet(pq)), ("cudf", lambda: cudf.read_parquet(pq))]:
        for warm in [False, True]:
            if not warm: drop(pq)
            t, df = timed(f, sync=True)
            pres.setdefault(f"{lib}-{'warm' if warm else 'cold'}", []).append(t)
            del df
for name, ts in pres.items():
    emit(kind="parquet", op=name, **stats(ts))
os.remove(pq)
