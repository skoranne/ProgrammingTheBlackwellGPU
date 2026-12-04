# custatevec_direct.py: the cuStateVec C API (through cuquantum.bindings) on its own.
#   python custatevec_direct.py 20,24,26,28 REPS out.json
# 1. gate application: time of one apply_matrix (1-qubit H, controlled X, dense 2-qubit
#    unitary) per target position, effective bandwidth = 2 * bytes(state) / time;
# 2. sampling: sampler_create / sampler_preprocess / sampler_sample for 10^6 shots,
#    against NumPy (cumsum + searchsorted) on the Arm CPU;
# 3. projective measurement of one qubit (measure_on_z_basis with collapse).
import sys, time, json
import numpy as np, cupy as cp, cuquantum
from cuquantum.bindings import custatevec as cusv
sys.path.insert(0, __import__("os").path.dirname(__file__))
from qcommon import CuSV, random_layers, X, mem_available_bytes, dump

nlist = [int(x) for x in sys.argv[1].split(",")]
reps, out = int(sys.argv[2]), sys.argv[3]
res = {"gates": [], "sampling": [], "measure": []}
Hm = np.array([[1, 1], [1, -1]], np.complex128) / np.sqrt(2)
rng = np.random.default_rng(7)
U4 = np.linalg.qr(rng.normal(size=(4, 4)) + 1j * rng.normal(size=(4, 4)))[0]


def gpu_time(fn, reps):
    """per-call time from CUDA events around reps calls, best of 5 batches."""
    best = []
    for _ in range(5):
        e0, e1 = cp.cuda.Event(), cp.cuda.Event()
        e0.record(); [fn() for _ in range(reps)]; e1.record(); e1.synchronize()
        best.append(cp.cuda.get_elapsed_time(e0, e1) * 1e-3 / reps)
    return min(best), float(np.median(best))


for n in nlist:
    if 8 * 2 ** n * 2.5 > mem_available_bytes() - 6 * 2 ** 30:
        print("skip n =", n); continue
    s = CuSV(n, np.complex64)
    nbytes = 8 * 2 ** n
    for k in sorted({0, n // 2, n - 2}):
        for name, fn in (("H", lambda: s.apply(Hm, [k])),
                         ("CX", lambda: s.apply(X, [k], [k + 1])),
                         ("U4", lambda: s.apply(U4, [k, k + 1]))):
            fn()   # warm-up / workspace
            tmin, tmed = gpu_time(fn, reps)
            rec = dict(n=n, gate=name, target=k, tmin=tmin, tmed=tmed, GBs=2 * nbytes / tmin / 1e9)
            if name == "CX":   # touches only the half of the vector with control = 1
                rec["GBs_touched"] = nbytes / tmin / 1e9
            res["gates"].append(rec); print(json.dumps(rec), flush=True)
    # a random state for sampling
    s.sv[:] = 0; s.sv[0] = 1
    s.run(random_layers(n, 4)[1]); cp.cuda.Device().synchronize()
    nshots = 1_000_000
    for r in range(3):
        t0 = time.perf_counter()  # [sampler]
        sampler, wsz = cusv.sampler_create(s.h, s.sv.data.ptr, s.cdt, n, nshots)
        ws = cp.empty(max(wsz, 1), cp.uint8)
        cusv.sampler_preprocess(s.h, sampler, ws.data.ptr, wsz)
        cp.cuda.Device().synchronize(); t1 = time.perf_counter()
        bits = np.empty(nshots, np.int64)
        rnd = np.sort(np.random.default_rng(r).random(nshots))
        cusv.sampler_sample(s.h, sampler, bits.ctypes.data, list(range(n)), n,
                            rnd.ctypes.data, nshots, cusv.SamplerOutput.RANDNUM_ORDER)
        t2 = time.perf_counter()
        cusv.sampler_destroy(sampler)  # [/sampler]
        # CPU reference: probabilities on the host, cumulative sum, binary search
        t3 = time.perf_counter()
        p = np.abs(cp.asnumpy(s.sv).astype(np.complex128)) ** 2
        t4 = time.perf_counter()
        c = np.cumsum(p); c /= c[-1]
        ref = np.searchsorted(c, rnd, side="right")
        t5 = time.perf_counter()
        agree = float(np.mean(ref == bits))
        rec = dict(n=n, shots=nshots, gpu_pre=t1 - t0, gpu_sample=t2 - t1,
                   cpu_copy=t4 - t3, cpu_sample=t5 - t4, agree=agree)
        res["sampling"].append(rec); print(json.dumps(rec), flush=True)
    for r in range(3):
        t0 = time.perf_counter()
        parity = cusv.measure_on_z_basis(s.h, s.sv.data.ptr, s.cdt, n, [0], 1, 0.5,
                                         cusv.Collapse.NORMALIZE_AND_ZERO)
        cp.cuda.Device().synchronize()
        rec = dict(n=n, t=time.perf_counter() - t0, parity=int(parity),
                   norm=float(cp.sum(cp.abs(s.sv) ** 2)))
        res["measure"].append(rec); print(json.dumps(rec), flush=True)
    s.close(); del s
    cp.get_default_memory_pool().free_all_blocks()
    dump(out, res)
dump(out, res)
