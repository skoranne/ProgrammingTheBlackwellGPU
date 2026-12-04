# warp_pdf_nbody.py : NVIDIA Warp on the GB10.
#  (1) the pair distribution function of Chapter 17 (src/bench/pdf.cpp) written as a Warp kernel,
#      same atoms (splitmix64 positions), same 1024 bins; one global histogram or C private copies;
#  (2) one all-pairs softened-gravity n-body step (leapfrog);
# each on Warp "cuda:0", Warp "cpu" and a numpy baseline.  Usage: python warp_pdf_nbody.py [pdf|nbody|compile]
import sys, time, os, tempfile
import numpy as np
import warp as wp

NB = wp.constant(1024)
BOX = 100.0
SCALE = NB / (BOX * 1.7321)


def mix64(x):  # splitmix64 finaliser of src/bench/bench.h, vectorized on uint64
    x = x + np.uint64(0x9E3779B97F4A7C15)
    x = (x ^ (x >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9)
    x = (x ^ (x >> np.uint64(27))) * np.uint64(0x94D049BB133111EB)
    return x ^ (x >> np.uint64(31))


def atoms(n):  # p[i] = box * unit_float(i + 5), as in pdf.cpp
    with np.errstate(over="ignore"):
        u = (mix64(np.arange(3 * n, dtype=np.uint64) + np.uint64(5)) >> np.uint64(40)).astype(np.float32)
    return (np.float32(BOX) * (u * np.float32(1.0 / 16777216.0))).reshape(n, 3)


# ---- (1) pair distribution function -----------------------------------------------
@wp.kernel
def pdf_kernel(p: wp.array(dtype=wp.vec3), n: int, scale: float, copies: int,
               hist: wp.array2d(dtype=wp.int32)):
    i = wp.tid()
    c = i % copies                      # private histogram copy of this thread
    pi = p[i]
    for j in range(i + 1, n):
        b = int(wp.length(pi - p[j]) * scale)
        wp.atomic_add(hist, c, b, 1)


@wp.kernel
def reduce_copies(h: wp.array2d(dtype=wp.int32), copies: int, out: wp.array(dtype=wp.int64)):
    b = wp.tid()
    s = wp.int64(0)
    for c in range(copies):
        s += wp.int64(h[c, b])
    out[b] = s


TILE = wp.constant(128)


@wp.kernel
def pdf_tile_kernel(p: wp.array(dtype=wp.vec3), n: int, scale: float, hist: wp.array(dtype=wp.int32)):
    # block-private histogram in shared memory (the scheme of pdf.cpp); tile_scatter_add is
    # cooperative, so all threads of the block run the same j range and mask j <= i
    blk, lane = wp.tid()
    i = blk * TILE + lane
    bins = wp.tile_zeros(shape=NB, dtype=wp.int32, storage="shared")
    pi = p[wp.min(i, n - 1)]
    for j in range(blk * TILE + 1, n):
        b = int(wp.length(pi - p[j]) * scale)
        wp.tile_scatter_add(bins, b, 1, j > i and i < n)
    wp.tile_atomic_add(hist, bins)


def pdf_warp_tile(p_np, reps):
    n = p_np.shape[0]
    p = wp.array(p_np, dtype=wp.vec3, device="cuda:0")
    h = wp.zeros(NB, dtype=wp.int32, device="cuda:0")
    best = 1e30
    for r in range(reps):
        wp.synchronize_device("cuda:0")
        t = time.perf_counter()
        h.zero_()
        wp.launch_tiled(pdf_tile_kernel, dim=(n + TILE - 1) // TILE, inputs=[p, n, SCALE, h], block_dim=TILE)
        res = h.numpy().astype(np.int64)
        best = min(best, time.perf_counter() - t)
    return best, res


def pdf_warp(p_np, device, copies, reps):
    n = p_np.shape[0]
    p = wp.array(p_np, dtype=wp.vec3, device=device)
    h = wp.zeros((copies, NB), dtype=wp.int32, device=device)
    out = wp.zeros(NB, dtype=wp.int64, device=device)
    best = 1e30
    for r in range(reps):
        wp.synchronize_device(device)
        t = time.perf_counter()
        h.zero_()
        wp.launch(pdf_kernel, dim=n, inputs=[p, n, SCALE, copies, h], device=device)
        wp.launch(reduce_copies, dim=NB, inputs=[h, copies, out], device=device)
        res = out.numpy()               # copy-back included, as in pdf.cpp
        best = min(best, time.perf_counter() - t)
    return best, res


def pdf_numpy(p, reps, chunk=512):
    n = p.shape[0]
    best = 1e30
    for r in range(reps):
        t = time.perf_counter()
        hist = np.zeros(NB, dtype=np.int64)
        for a in range(0, n, chunk):
            blk = p[a:a + chunk]
            d = np.sqrt(((blk[:, None, :] - p[None, a:, :]) ** 2).sum(-1, dtype=np.float32))
            ii = np.arange(blk.shape[0])[:, None]
            jj = np.arange(n - a)[None, :]
            b = (d[jj > ii] * np.float32(SCALE)).astype(np.int64)
            hist += np.bincount(b, minlength=NB)[:NB]
        best = min(best, time.perf_counter() - t)
    return best, hist


def run_pdf():
    print("# kernel variant n pairs seconds Gpairs_per_s peak_r equal_to_ref")
    for n in (4096, 8192, 16384, 32768, 65536, 131072, 262144):
        p = atoms(n)
        pairs = n * (n - 1) // 2
        ref = None
        rows = []
        for copies in (1, 64):
            t, h = pdf_warp(p, "cuda:0", copies, 5 if n <= 65536 else 3)
            rows.append((f"warp_gpu_c{copies}", t, h))
            ref = h if ref is None else ref
        if True:
            t, h = pdf_warp_tile(p, 3)
            rows.append(("warp_gpu_tile", t, h))
        if n <= 16384:
            t, h = pdf_warp(p, "cpu", 1, 2)
            rows.append(("warp_cpu", t, h))
        if n <= 8192:
            t, h = pdf_numpy(p, 2)
            rows.append(("numpy", t, h))
        for name, t, h in rows:
            assert h.sum() == pairs, (name, h.sum(), pairs)
            peak = (int(np.argmax(h)) + 0.5) / SCALE
            print(f"pdf {name} {n} {pairs} {t:.6g} {pairs / t / 1e9:.4g} {peak:.2f} {int(np.array_equal(h, ref))}",
                  flush=True)


# ---- (2) all-pairs n-body -----------------------------------------------------------
@wp.kernel
def nbody_accel(x: wp.array(dtype=wp.vec3), m: wp.array(dtype=float), n: int, eps2: float,
                a: wp.array(dtype=wp.vec3)):
    i = wp.tid()
    xi = x[i]
    acc = wp.vec3(0.0, 0.0, 0.0)
    for j in range(n):
        d = x[j] - xi
        r2 = wp.dot(d, d) + eps2
        inv = 1.0 / wp.sqrt(r2)
        acc += d * (m[j] * inv * inv * inv)
    a[i] = acc


@wp.kernel
def leapfrog(x: wp.array(dtype=wp.vec3), v: wp.array(dtype=wp.vec3), a: wp.array(dtype=wp.vec3), dt: float):
    i = wp.tid()
    v[i] = v[i] + a[i] * dt
    x[i] = x[i] + v[i] * dt


def nbody_numpy_accel(x, m, eps2, dtype, chunk=1024):
    x = x.astype(dtype); m = m.astype(dtype)
    a = np.empty_like(x)
    for s in range(0, x.shape[0], chunk):
        d = x[None, :, :] - x[s:s + chunk, None, :]
        r2 = (d * d).sum(-1) + dtype(eps2)
        w = m[None, :] / (r2 * np.sqrt(r2))
        a[s:s + chunk] = (d * w[:, :, None]).sum(1)
    return a


def run_nbody():
    eps2, dt, steps = 1e-2, 1e-3, 10
    print("# nbody variant n seconds_per_step Ginteractions_per_s max_rel_err_vs_fp64")
    for n in (1024, 4096, 16384, 65536, 131072):
        rng = np.random.default_rng(1)
        x0 = rng.standard_normal((n, 3)).astype(np.float32)
        m = (rng.random(n).astype(np.float32) + 0.5) / n
        ref = nbody_numpy_accel(x0, m, eps2, np.float64) if n <= 16384 else None
        devs = ["cuda:0"] + (["cpu"] if n <= 16384 else [])
        for dev in devs:
            x = wp.array(x0, dtype=wp.vec3, device=dev)
            v = wp.zeros(n, dtype=wp.vec3, device=dev)
            a = wp.zeros(n, dtype=wp.vec3, device=dev)
            mm = wp.array(m, dtype=float, device=dev)
            wp.launch(nbody_accel, dim=n, inputs=[x, mm, n, eps2, a], device=dev)
            err = None
            if ref is not None:
                err = float(np.max(np.linalg.norm(a.numpy() - ref, axis=1) / np.linalg.norm(ref, axis=1)))
            best = 1e30
            k = steps if (dev != "cpu" or n <= 4096) else 1
            for r in range(5 if dev != "cpu" else 2):
                wp.synchronize_device(dev)
                t = time.perf_counter()
                for s in range(k):
                    wp.launch(nbody_accel, dim=n, inputs=[x, mm, n, eps2, a], device=dev)
                    wp.launch(leapfrog, dim=n, inputs=[x, v, a, dt], device=dev)
                wp.synchronize_device(dev)
                best = min(best, (time.perf_counter() - t) / k)
            name = "warp_gpu" if dev != "cpu" else "warp_cpu"
            print(f"nbody {name} {n} {best:.6g} {n * n / best / 1e9:.4g} {err if err is not None else 'nan'}",
                  flush=True)
        if n <= 16384:
            best = 1e30
            for r in range(2):
                t = time.perf_counter()
                a32 = nbody_numpy_accel(x0, m, eps2, np.float32)
                best = min(best, time.perf_counter() - t)
            err = float(np.max(np.linalg.norm(a32 - ref, axis=1) / np.linalg.norm(ref, axis=1)))
            print(f"nbody numpy_fp32 {n} {best:.6g} {n * n / best / 1e9:.4g} {err}", flush=True)


def run_compile():
    # cold JIT: fresh kernel cache directory, then the same module again (warm, in-memory) and in a new cache-hit run
    d = sys.argv[2] if len(sys.argv) > 2 else tempfile.mkdtemp(prefix="warpcache_")
    wp.config.kernel_cache_dir = d
    wp.init()
    x = wp.zeros(1024, dtype=wp.vec3); v = wp.zeros_like(x); a = wp.zeros_like(x); m = wp.ones(1024, dtype=float)
    t = time.perf_counter()
    wp.launch(nbody_accel, dim=1024, inputs=[x, m, 1024, 1e-2, a]); wp.synchronize()
    t1 = time.perf_counter() - t
    t = time.perf_counter()
    wp.launch(nbody_accel, dim=1024, inputs=[x, m, 1024, 1e-2, a]); wp.synchronize()
    t2 = time.perf_counter() - t
    print(f"compile cache_dir={d} first_launch_s={t1:.4g} second_launch_s={t2:.4g}", flush=True)


if __name__ == "__main__":
    what = sys.argv[1] if len(sys.argv) > 1 else "pdf"
    if what != "compile":
        wp.init()
        print("# warp", wp.config.version, "device", wp.get_device("cuda:0").name, "cpu threads: warp cpu kernels serial")
    {"pdf": run_pdf, "nbody": run_nbody, "compile": run_compile}[what]()
