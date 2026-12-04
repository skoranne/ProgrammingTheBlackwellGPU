# cccl_py.py : the Python cuda.compute (package cuda-cccl 1.3.0) against CuPy 14.2 on the GB10.
#   python cccl_py.py first <case>        first-call cost in a fresh process (import, JIT, first run, second run)
#   python cccl_py.py bench lgmin lgmax rounds
# Every result is checked against NumPy on the host.
import os
import sys
import time

T0 = time.perf_counter()
import numpy as np
import cupy as cp
import cuda.compute as cc

T_IMPORT = time.perf_counter() - T0


def sync():
    cp.cuda.Stream.null.synchronize()


def timed(f):
    sync()
    t = time.perf_counter()
    f()
    sync()
    return time.perf_counter() - t


def data(kind, n, seed=1):
    rng = np.random.default_rng(seed)
    if kind == "f32":
        return rng.random(n, dtype=np.float32)
    if kind == "u32s":
        return rng.integers(0, 256, n, dtype=np.uint32)
    if kind == "u32":
        return rng.integers(0, 2**32, n, dtype=np.uint32)
    return rng.integers(0, 2**64, n, dtype=np.uint64, endpoint=False)


def add(a, b):  # a user-defined operator, compiled by numba-cuda
    return a + b


# ------------------------------------------------------------------ first-call cost
def first(case):
    n = 1 << 20
    t = time.perf_counter()
    cp.cuda.runtime.getDeviceCount()
    x0 = cp.zeros(1, cp.float32)
    sync()
    t_ctx = time.perf_counter() - t
    h = data({"reduce": "f32", "scan": "u32s", "sort": "u32"}[case.split("_", 1)[1].split("_")[0]], n)
    d = cp.asarray(h)
    o = cp.empty(1 if "reduce" in case else n, d.dtype)
    if case == "cc_reduce":
        f = lambda: cc.reduce_into(d_in=d, d_out=o, op=cc.OpKind.PLUS, num_items=n, h_init=np.zeros(1, np.float32))
    elif case == "cc_reduce_pyop":
        f = lambda: cc.reduce_into(d_in=d, d_out=o, op=add, num_items=n, h_init=np.zeros(1, np.float32))
    elif case == "cc_scan":
        f = lambda: cc.inclusive_scan(d_in=d, d_out=o, op=cc.OpKind.PLUS, init_value=None, num_items=n)
    elif case == "cc_sort":
        f = lambda: cc.radix_sort(d_in_keys=d, d_out_keys=o, num_items=n, order=cc.SortOrder.ASCENDING)
    elif case == "cupy_reduce":
        f = lambda: o.__setitem__(0, d.sum())
    elif case == "cupy_scan":
        f = lambda: cp.cumsum(d, out=o)
    elif case == "cupy_sort":
        f = lambda: o.__setitem__(slice(None), cp.sort(d))
    t1 = timed(f)
    t2 = timed(f)
    ok = check(case.split("_")[1], h, o)
    print(f"RESULT op=first case={case} import_s={T_IMPORT:.3f} ctx_s={t_ctx:.3f} first_s={t1:.4f} "
          f"second_ms={t2*1e3:.4f} ok={ok} cupy_cache={os.environ.get('CUPY_CACHE_DIR','default')}")


def check(op, h, o):
    g = cp.asnumpy(o)
    if op == "reduce":
        ref = h.astype(np.float64).sum()
        return int(abs(float(g[0]) - ref) / ref < 1e-5)
    if op == "scan":
        return int(np.array_equal(g, np.cumsum(h, dtype=h.dtype)))
    return int(np.array_equal(g, np.sort(h)))


# ------------------------------------------------------------------ throughput
def bench(lo, hi, rounds):
    print(f"# cuda.compute (cuda-cccl {__import__('importlib.metadata').metadata.version('cuda-cccl')}), "
          f"CuPy {cp.__version__}, accelerators {cp._core.get_routine_accelerators()} "
          f"{cp._core.get_reduction_accelerators()}")
    for lg in range(lo, hi + 1, 2):
        n = 1 << lg
        cases = []
        # reduce
        h = data("f32", n)
        d = cp.asarray(h)
        o = cp.empty(1, cp.float32)
        z = np.zeros(1, np.float32)
        r = cc.make_reduce_into(d_in=d, d_out=o, op=cc.OpKind.PLUS, h_init=z)
        tb = r(temp_storage=None, d_in=d, d_out=o, num_items=n, op=cc.OpKind.PLUS, h_init=z)
        tmp = cp.empty(max(tb, 1), cp.uint8)
        cases.append(("reduce_f32", "cc_object", lambda: r(temp_storage=tmp, d_in=d, d_out=o, num_items=n,
                                                           op=cc.OpKind.PLUS, h_init=z), (h, o), 4))
        cases.append(("reduce_f32", "cc_oneshot", lambda: cc.reduce_into(d_in=d, d_out=o, op=cc.OpKind.PLUS,
                                                                         num_items=n, h_init=z), (h, o), 4))
        cases.append(("reduce_f32", "cupy", lambda: o.__setitem__(0, d.sum()), (h, o), 4))
        run(cases, lg, n, rounds)
        del d, o, tmp, h
        # scan
        cases = []
        h = data("u32s", n)
        d = cp.asarray(h)
        o = cp.empty(n, cp.uint32)
        s = cc.make_inclusive_scan(d_in=d, d_out=o, op=cc.OpKind.PLUS, init_value=None)
        tb = s(temp_storage=None, d_in=d, d_out=o, op=cc.OpKind.PLUS, init_value=None, num_items=n)
        tmp = cp.empty(max(tb, 1), cp.uint8)
        cases.append(("scan_u32", "cc_object", lambda: s(temp_storage=tmp, d_in=d, d_out=o, op=cc.OpKind.PLUS,
                                                         init_value=None, num_items=n), (h, o), 8))
        cases.append(("scan_u32", "cc_oneshot", lambda: cc.inclusive_scan(d_in=d, d_out=o, op=cc.OpKind.PLUS,
                                                                          init_value=None, num_items=n), (h, o), 8))
        cases.append(("scan_u32", "cupy", lambda: cp.cumsum(d, out=o), (h, o), 8))
        run(cases, lg, n, rounds)
        del d, o, tmp, h
        # sorts
        for kind, op in (("u32", "sort_u32"), ("u64", "sort_u64")):
            cases = []
            h = data(kind, n)
            d = cp.asarray(h)
            o = cp.empty_like(d)
            k = cc.make_radix_sort(d_in_keys=d, d_out_keys=o, d_in_values=None, d_out_values=None,
                                   order=cc.SortOrder.ASCENDING)
            tb = k(temp_storage=None, d_in_keys=d, d_out_keys=o, d_in_values=None, d_out_values=None, num_items=n)
            tmp = cp.empty(max(tb, 1), cp.uint8)
            cases.append((op, "cc_object", lambda: k(temp_storage=tmp, d_in_keys=d, d_out_keys=o, d_in_values=None,
                                                     d_out_values=None, num_items=n), (h, o), 0))
            cases.append((op, "cc_oneshot", lambda: cc.radix_sort(d_in_keys=d, d_out_keys=o, num_items=n,
                                                                  order=cc.SortOrder.ASCENDING), (h, o), 0))
            cases.append((op, "cupy", lambda: o.__setitem__(slice(None), cp.sort(d)), (h, o), 0))
            run(cases, lg, n, rounds)
            del d, o, tmp, h
        cp.get_default_memory_pool().free_all_blocks()


def run(cases, lg, n, rounds):
    ts = {c[1]: [] for c in cases}
    oks = {}
    for c in cases:  # warm-up and check
        c[2]()
        sync()
        oks[c[1]] = check(c[0].split("_")[0], *c[3])
    for _ in range(rounds):  # interleaved rounds
        for c in cases:
            ts[c[1]].append(timed(c[2]))
    for c in cases:
        t = sorted(ts[c[1]])
        mn, md = t[0], t[len(t) // 2]
        rate, unit = (c[4] * n / mn * 1e-9, "GB/s") if c[4] else (n / mn * 1e-6, "Mkeys/s")
        print(f"RESULT op={c[0]} impl={c[1]} lg={lg} n={n} min_ms={mn*1e3:.4f} med_ms={md*1e3:.4f} "
              f"rate={rate:.3f} unit={unit} ok={oks[c[1]]}", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "first":
        first(sys.argv[2])
    else:
        bench(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
