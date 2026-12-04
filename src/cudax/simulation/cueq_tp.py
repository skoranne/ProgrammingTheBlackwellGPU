# cueq_tp.py : cuEquivariance 0.14 (JAX frontend) on the GB10.
# The channelwise tensor product of NequIP/MACE message passing: node features x (C x 0e + C x 1o + C x 2e)
# times the spherical harmonics of the edge vector (0e + 1o + 2e + 3o), with one weight per path and channel,
# outputs filtered to l <= 3.  Methods: "naive" (JAX/XLA reference) and "uniform_1d" (the CUDA segmented-
# polynomial kernel of cuequivariance-ops-jax).  Errors against naive in float64; forward and forward+backward
# time on the GPU; naive on the CPU backend as a baseline.  Usage: python cueq_tp.py
import os, time, sys
os.environ.setdefault("XLA_PYTHON_CLIENT_PREALLOCATE", "false")
import numpy as np
import jax, jax.numpy as jnp
jax.config.update("jax_enable_x64", True)
import cuequivariance as cue, cuequivariance_jax as cuex

SH = cue.Irreps("O3", "0e + 1o + 2e + 3o")


def poly(C):
    irr = cue.Irreps("O3", f"{C}x0e + {C}x1o + {C}x2e")
    e = cue.descriptors.channelwise_tensor_product(irr, SH, SH).squeeze_modes().flatten_coefficient_modes()
    return irr, e


def make_fn(e, irr, method, dtype, grad):
    def f(w, x, y):
        X = cuex.RepArray(irr, x, cue.ir_mul)
        Y = cuex.RepArray(SH, y, cue.ir_mul)
        return cuex.equivariant_polynomial(e, [w, X, Y], method=method).array
    if not grad:
        return jax.jit(f)
    # backward of a scalar function of the output: gradients w.r.t. weights, features and harmonics (forces)
    return jax.jit(jax.grad(lambda w, x, y: jnp.sum(f(w, x, y) ** 2), argnums=(0, 1, 2)))


def timeit(fn, args, reps):
    jax.block_until_ready(fn(*args))
    best, ts = 1e30, []
    for r in range(reps):
        t = time.perf_counter(); jax.block_until_ready(fn(*args)); ts.append(time.perf_counter() - t)
    return min(ts), float(np.median(ts))


def main():
    gpu, cpu = jax.devices("cuda")[0], jax.devices("cpu")[0]
    print(f"# jax {jax.__version__} cuequivariance {cue.__version__} gpu {gpu.device_kind} cpu threads {os.cpu_count()}")
    print("# tp C E in_dim out_dim paths variant pass min_s median_s Medges_per_s max_abs_err rel_err")
    Cs = [int(c) for c in sys.argv[1].split(",")] if len(sys.argv) > 1 else [32, 64, 128]
    Es = [int(c) for c in sys.argv[2].split(",")] if len(sys.argv) > 2 else [4096, 16384, 65536, 262144]
    for C in Cs:
        irr, e = poly(C)
        out_dim = e.outputs[0].dim
        npaths = e.polynomial.operations[0][1].num_paths if hasattr(e, "polynomial") else -1
        for E in Es:
            if E * out_dim * 4 > 2.0e9:      # keep the output below 2 GB
                continue
            k = jax.random.split(jax.random.key(C * 1000 + E), 3)
            w64 = jax.random.normal(k[0], (e.inputs[0].dim,), jnp.float64)
            x64 = jax.random.normal(k[1], (E, irr.dim), jnp.float64)
            y64 = jax.random.normal(k[2], (E, SH.dim), jnp.float64)
            a64 = [jax.device_put(a, gpu) for a in (w64, x64, y64)]
            a32 = [a.astype(jnp.float32) for a in a64]
            ref = make_fn(e, irr, "naive", jnp.float64, False)(*a64)
            scale = float(jnp.max(jnp.abs(ref)))
            for grad in (False, True):
                pas = "fwd+bwd" if grad else "fwd"
                rows = {}
                # the XLA compile of the naive backward explodes at C=64, E=16384 (over 7 minutes and 88 GB of host
                # memory before it was stopped): run it only for C=32, or C=64 with E=4096
                meths = ("naive", "uniform_1d") if (not grad or C <= 32 or (C <= 64 and E <= 4096)) else ("uniform_1d",)
                fns = {m: make_fn(e, irr, m, jnp.float32, grad) for m in meths}
                for m in fns:  # warm-up / compile
                    t = time.perf_counter(); jax.block_until_ready(fns[m](*a32))
                    print(f"compile {C} {E} gpu_{m}_fp32 {pas} first_call_s {time.perf_counter() - t:.4g}", flush=True)
                res = {m: [] for m in fns}
                for r in range(7):            # interleave the two methods
                    for m in fns:
                        t = time.perf_counter(); jax.block_until_ready(fns[m](*a32)); res[m].append(time.perf_counter() - t)
                for m in fns:
                    err = rel = float("nan")
                    if not grad:
                        out = fns[m](*a32)
                        err = float(jnp.max(jnp.abs(out.astype(jnp.float64) - ref)))
                        rel = err / scale
                    tmin, tmed = min(res[m]), float(np.median(res[m]))
                    print(f"tp {C} {E} {irr.dim} {out_dim} {npaths} gpu_{m}_fp32 {pas} {tmin:.5g} {tmed:.5g} "
                          f"{E / tmin / 1e6:.4g} {err:.3g} {rel:.3g}", flush=True)
                if E <= 16384 and (not grad or C <= 32):
                    c32 = [jax.device_put(a, cpu) for a in a32]
                    fc = make_fn(e, irr, "naive", jnp.float32, grad)
                    tmin, tmed = timeit(fc, c32, 3)
                    err = rel = float("nan")
                    if not grad:
                        err = float(jnp.max(jnp.abs(jax.device_put(fc(*c32), gpu).astype(jnp.float64) - ref)))
                        rel = err / scale
                    print(f"tp {C} {E} {irr.dim} {out_dim} {npaths} cpu_naive_fp32 {pas} {tmin:.5g} {tmed:.5g} "
                          f"{E / tmin / 1e6:.4g} {err:.3g} {rel:.3g}", flush=True)


if __name__ == "__main__":
    main()
