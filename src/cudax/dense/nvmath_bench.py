# nvmath_bench.py: nvmath-python on the GB10.
#  1. host API: matmul with a fused bias+ReLU epilogue (stateless call, and a stateful Matmul with plan + autotune)
#     against CuPy (matmul, then add and maximum);
#  2. tensor contraction "mhkn,ukvh->munv" through nvmath.tensor (cuTENSOR) against cupy.einsum;
#  3. device API: cuSolverDx batched Cholesky factor + solve inside a numba-cuda kernel against
#     cupyx.lapack.posv (cuSOLVER potrfBatched + potrsBatched).
# Run: python nvmath_bench.py [rounds]
import sys, time, numpy as np, cupy as cp, nvmath
from numba import cuda

rounds = int(sys.argv[1]) if len(sys.argv) > 1 else 5
ev0, ev1 = cp.cuda.Event(), cp.cuda.Event()
def tdev(f, it):
    ev0.record(); [f() for _ in range(it)]; ev1.record(); ev1.synchronize()
    return cp.cuda.get_elapsed_time(ev0, ev1) * 1e-3 / it
def bench(fs, rounds, target=0.1):
    its = {}
    for k, f in fs.items():
        f(); cp.cuda.Device().synchronize(); t = tdev(f, 1); its[k] = max(1, min(200, int(target / max(t, 1e-7))))
    ts = {k: [] for k in fs}
    for _ in range(rounds):
        for k, f in fs.items(): ts[k].append(tdev(f, its[k]))
    return {k: (min(v), sorted(v)[len(v) // 2]) for k, v in ts.items()}

print("# nvmath-python", nvmath.__version__, "cupy", cp.__version__, "rounds", rounds)
# ---- 1. matmul with epilogue -------------------------------------------------------------------
from nvmath.linalg.advanced import matmul, Matmul, MatmulEpilog
for n in (1024, 4096):
    a = cp.random.rand(n, n, dtype=cp.float32).astype(cp.float16) - 0.5
    b = cp.random.rand(n, n, dtype=cp.float32).astype(cp.float16) - 0.5
    bias = (cp.random.rand(n, 1, dtype=cp.float32).astype(cp.float16) - 0.5)
    mm = Matmul(a, b); mm.plan(epilog=MatmulEpilog.RELU_BIAS, epilog_inputs={"bias": bias}); mm.autotune(iterations=5)
    fs = {"cupy_matmul_add_relu": lambda: cp.maximum(a @ b + bias, 0),
          "nvmath_matmul_RELU_BIAS": lambda: matmul(a, b, epilog=MatmulEpilog.RELU_BIAS, epilog_inputs={"bias": bias}),
          "nvmath_Matmul_planned_autotuned": lambda: mm.execute()}
    ref = cp.maximum(a.astype(cp.float32) @ b.astype(cp.float32) + bias.astype(cp.float32), 0)
    for k, f in fs.items():
        d = f(); e = float(cp.abs(d.astype(cp.float32) - ref).max() / cp.abs(ref).max())
        print(f"# check {k} n={n} maxrel {e:.2e}")
    for k, (tmin, tmed) in bench(fs, rounds).items():
        print(f"matmul_epi FP16 n={n} {k} min_ms {tmin*1e3:.4f} med_ms {tmed*1e3:.4f} TFLOPS {2*n**3/tmin*1e-12:.1f}")
    mm.free()
# ---- 2. tensor contraction ---------------------------------------------------------------------
m = n_ = u = 96; v = h = k = 64
A = cp.random.rand(m, h, k, n_, dtype=cp.float32); B = cp.random.rand(u, k, v, h, dtype=cp.float32)
# column-major extents in the C++ program = reversed axes here; the contraction is the same
fs = {"cupy_einsum": lambda: cp.einsum("mhkn,ukvh->munv", A, B),
      "nvmath_tensor_binary_contraction": lambda: nvmath.tensor.binary_contraction("mhkn,ukvh->munv", A, B)}
r0 = fs["cupy_einsum"](); r1 = fs["nvmath_tensor_binary_contraction"]()
print("# check contraction maxrel %.2e" % float(cp.abs(r0 - r1).max() / cp.abs(r0).max()))
fl = 2.0 * m * n_ * u * v * h * k
for kk, (tmin, tmed) in bench(fs, rounds).items():
    print(f"contraction FP32 {kk} min_ms {tmin*1e3:.3f} med_ms {tmed*1e3:.3f} TFLOPS {fl/tmin*1e-12:.2f}")
# ---- 3. cuSolverDx in a numba kernel -----------------------------------------------------------
# Workaround (nvmath-python 1.0.1): GB10 is detected as compute capability "12.1a", which compares greater than
# MAX_SUPPORTED_CC = 12.1 and is rejected; allow the arch-specific variant of the same capability.
import nvmath.device.common as _c, nvmath.device.common_cuda as _cc
_c.MAX_SUPPORTED_CC = _cc.ComputeCapability(_c.MAX_SUPPORTED_CC.major, _c.MAX_SUPPORTED_CC.minor, "a")
from nvmath.device import CholeskySolver
import cupyx.lapack
for N, dt in ((16, np.float32), (32, np.float32), (32, np.float64), (64, np.float64)):
    batch = 65536 if N <= 32 else 16384
    sol = CholeskySolver(size=(N, N, 1), precision=dt, execution="Block", fill_mode="lower",
                         arrangement=("col_major", "col_major"), batches_per_block="suggested", block_dim="suggested")
    bpb, lda, ldb = sol.batches_per_block, sol.lda, sol.ldb
    asz, bsz, bd = sol.a_size(), sol.b_size(), sol.block_dim
    nthr = bd[0] * bd[1] * bd[2]

    @cuda.jit
    def chol_kernel(a, b, info):        # a: (batch, N, N) column-major per matrix, b: (batch, N)
        sa = cuda.shared.array(shape=(asz,), dtype=dt); sb = cuda.shared.array(shape=(bsz,), dtype=dt)
        si = cuda.shared.array(shape=(bpb,), dtype=np.int32)
        tid = cuda.threadIdx.x + cuda.threadIdx.y * bd[0] + cuda.threadIdx.z * bd[0] * bd[1]
        base = cuda.blockIdx.x * bpb
        for idx in range(tid, bpb * N * N, nthr):
            q = idx // (N * N); r = idx % (N * N); j = r // N; i = r % N
            sa[q * lda * N + j * lda + i] = a[base + q, j, i]
        for idx in range(tid, bpb * N, nthr):
            q = idx // N; i = idx % N; sb[q * ldb + i] = b[base + q, i]
        cuda.syncthreads()
        sol.factorize(sa, si)
        cuda.syncthreads()
        sol.solve(sa, sb)
        cuda.syncthreads()
        for idx in range(tid, bpb * N, nthr):
            q = idx // N; i = idx % N; b[base + q, i] = sb[q * ldb + i]
        if tid < bpb:
            info[base + tid] = si[tid]

    X = cp.random.rand(batch, N, N).astype(dt)
    S = (X + X.transpose(0, 2, 1)) * 0.5 + N * cp.eye(N, dtype=dt)       # SPD, symmetric (layout irrelevant)
    xt = cp.random.rand(batch, N).astype(dt); rhs = cp.einsum("bij,bj->bi", S, xt)
    bw = cp.empty_like(rhs); inf = cp.zeros(batch, dtype=cp.int32)
    grid = batch // bpb
    def dx():
        bw[...] = rhs; chol_kernel[grid, bd](S, bw, inf)
    def lib():
        return cupyx.lapack.posv(S, rhs[..., None])
    dx(); cp.cuda.Device().synchronize(); y = lib()
    e_dx = float(cp.abs(bw - xt).max() / cp.abs(xt).max()); e_lib = float(cp.abs(y[..., 0] - xt).max() / cp.abs(xt).max())
    print(f"# cholesky N={N} {np.dtype(dt).name} batch={batch} bpb={bpb} block={bd} info_max={int(inf.max())} "
          f"err_dx {e_dx:.2e} err_posv {e_lib:.2e}")
    for kk, (tmin, tmed) in bench({"cusolverdx_numba_kernel": dx, "cupyx_lapack_posv_batched": lib}, rounds).items():
        print(f"cholesky_solve {np.dtype(dt).name} N={N} batch={batch} {kk} min_ms {tmin*1e3:.4f} med_ms {tmed*1e3:.4f} "
              f"us_per_system {tmin/batch*1e6:.4f}")
