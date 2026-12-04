# dsbench.py: timing helpers shared by the data-science benchmarks of the CUDA-X chapter.
# Every timed region ends with a device synchronization when the GPU is involved;
# results are printed as one JSON object per line (prefix "R ") and parsed by summarize.py.
import json, os, statistics, sys, time

def gpu_sync():
    try:
        import cupy
        cupy.cuda.runtime.deviceSynchronize()
    except Exception:
        pass

def timed(fn, sync=False):
    if sync:
        gpu_sync()
    t0 = time.perf_counter()
    out = fn()
    if sync:
        gpu_sync()
    return time.perf_counter() - t0, out

def emit(**kw):
    print("R " + json.dumps(kw), flush=True)

def stats(ts):
    return dict(min=min(ts), median=statistics.median(ts), n=len(ts))

def header(name):
    import platform
    emit(kind="header", bench=name, host=platform.node(), argv=sys.argv,
         omp=os.environ.get("OMP_NUM_THREADS"), time=time.strftime("%Y-%m-%dT%H:%M:%S"))

def probe():
    """Record the state of the shared GPU: latency of a tiny kernel + sync, and a
    512 MB streaming bandwidth (read + write), so every result file carries it."""
    import numpy as np, cupy as cp
    a = cp.ones(1000); gpu_sync()
    ts = []
    for _ in range(100):
        t, _ = timed(lambda: a + 1, sync=True); ts.append(t)
    x = cp.ones(2**27, dtype=cp.float32)
    bw = []
    for _ in range(10):
        t, _ = timed(lambda: x * 2, sync=True); bw.append(2 * x.nbytes / t / 1e9)
    del x
    ts = np.array(ts) * 1e6
    load = open("/proc/loadavg").read().split()[:3]
    emit(kind="probe", tiny_us_min=float(ts.min()), tiny_us_med=float(np.median(ts)),
         bw_gbs_max=max(bw), bw_gbs_med=float(np.median(bw)), loadavg=load)
