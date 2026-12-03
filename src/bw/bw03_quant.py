#!/usr/bin/env python3
"""bw03_quant.py : quantization error of low-precision GEMM operands.

For several input distributions, A (M x K) and B (K x N) are quantized along K
(rows of A, columns of B, the direction a tensor-core block scale runs) to:
  BF16, FP16, FP8 E4M3 / E5M2 with one FP32 scale per tensor,
  MXFP8 (E4M3) / MXFP6 (E2M3) / MXFP4 (E2M1) with one E8M0 scale per 32 elements
  (the conversion of the OCP MX specification, section 6.3),
  NVFP4 (E2M1, one E4M3 scale per 16 elements, one FP32 scale per tensor),
and two ablations that separate the two NVFP4 ingredients:
  MXFP4 ceil   (MXFP4 with the scale rounded up, so that no element is clipped),
  FP4/16/E8M0  (block of 16, power-of-two scale rounded up),  FP4/32/E4M3 (block of 32, E4M3 scale),
  NVFP4 without the per-tensor scale (E4M3 block scale used directly).
The GEMM of the dequantized operands (float64) is compared with the GEMM of the
FP32 inputs:  rel = ||C_q - C||_F / ||C||_F.  Element errors of A are reported too.

Usage: python3 bw03_quant.py [out_prefix]      (numpy only; runs in about a minute)
"""
import sys
import numpy as np

# ---------------------------------------------------------------- value grids
def fp_grid(ebits, mbits, bias, ncodes):
    """non-negative values of codes 0 .. ncodes-1 of an ExMy format (subnormals included)"""
    v = []
    for c in range(ncodes):
        e, m = c >> mbits, c & ((1 << mbits) - 1)
        v.append(2.0 ** (1 - bias) * (m / 2 ** mbits) if e == 0 else 2.0 ** (e - bias) * (1 + m / 2 ** mbits))
    return np.array(v)

GRID = {
    "e4m3": fp_grid(4, 3, 7, 127),    # 0x7F is NaN; max 448
    "e5m2": fp_grid(5, 2, 15, 124),   # 0x7C is +inf; max 57344
    "e2m3": fp_grid(2, 3, 1, 32),     # max 7.5
    "e3m2": fp_grid(3, 2, 3, 32),     # max 28
    "e2m1": fp_grid(2, 1, 1, 8),      # 0 .5 1 1.5 2 3 4 6
}
EMAX = {"e4m3": 8, "e5m2": 15, "e2m3": 2, "e3m2": 4, "e2m1": 2}   # exponent of the largest normal

def q_grid(x, g):
    """round |x| to the nearest grid value, ties to the even code, saturate; keep the sign"""
    a = np.minimum(np.abs(x), g[-1])
    i = np.clip(np.searchsorted(g, a), 1, len(g) - 1)
    lo, hi = g[i - 1], g[i]
    pick_hi = (a - lo > hi - a) | ((a - lo == hi - a) & ((i % 2) == 0))
    return np.sign(x) * np.where(pick_hi, hi, lo)

def q_bf16(x):
    u = x.astype(np.float32).view(np.uint32).astype(np.uint64)
    u = (u + 0x7FFF + ((u >> 16) & 1)) >> 16 << 16          # round to nearest even
    return u.astype(np.uint32).view(np.float32).astype(np.float64)

def q_fp16(x):
    return x.astype(np.float16).astype(np.float64)

def q_tensor_fp8(x, fmt):
    s = np.max(np.abs(x)) / GRID[fmt][-1]
    return q_grid(x / s, GRID[fmt]) * s

def blocks(x, bs):
    """view the last axis of x as blocks of bs"""
    r, k = x.shape
    return x.reshape(r, k // bs, bs)

def q_mx(x, fmt, bs=32, rule="floor"):
    """OCP MX conversion: X = 2^(floor(log2 amax) - emax_elem), elements clamped.
    rule="ceil": X = 2^ceil(log2(amax / max_elem)), the smallest power of two without clipping"""
    xb = blocks(x, bs)
    amax = np.max(np.abs(xb), axis=2, keepdims=True)
    if rule == "floor":
        e = np.floor(np.log2(np.where(amax > 0, amax, 1.0))) - EMAX[fmt]
    else:
        e = np.ceil(np.log2(np.where(amax > 0, amax, 1.0) / GRID[fmt][-1]))
    e = np.clip(e, -127, 127)                     # E8M0 range
    X = 2.0 ** e
    return (q_grid(xb / X, GRID[fmt]) * X).reshape(x.shape)

def q_nvfp4(x, bs=16, tensor_scale=True, scale_fmt="e4m3"):
    """two-level scaling: FP32 tensor scale s_t, E4M3 block scale per 16, E2M1 elements"""
    xb = blocks(x, bs)
    amax_t = np.max(np.abs(x))
    s_t = amax_t / (GRID["e4m3"][-1] * GRID["e2m1"][-1]) if tensor_scale else 1.0
    amax = np.max(np.abs(xb), axis=2, keepdims=True)
    sb = amax / GRID["e2m1"][-1] / s_t                       # ideal block scale, in units of s_t
    if scale_fmt == "e4m3":
        sbq = q_grid(sb, GRID["e4m3"])
    else:                                                    # power of two, rounded up (no clipping)
        sbq = 2.0 ** np.ceil(np.log2(np.where(sb > 0, sb, 1.0)))
    S = sbq * s_t
    with np.errstate(divide="ignore", invalid="ignore"):
        y = np.where(S > 0, q_grid(xb / np.where(S > 0, S, 1.0), GRID["e2m1"]) * S, 0.0)
    return y.reshape(x.shape)

FORMATS = [
    ("BF16",          lambda x: q_bf16(x),                         16.0),
    ("FP16",          lambda x: q_fp16(x),                         16.0),
    ("FP8 E4M3",      lambda x: q_tensor_fp8(x, "e4m3"),            8.0),
    ("FP8 E5M2",      lambda x: q_tensor_fp8(x, "e5m2"),            8.0),
    ("MXFP8 E4M3",    lambda x: q_mx(x, "e4m3"),                    8.25),
    ("MXFP8 ceil",    lambda x: q_mx(x, "e4m3", rule="ceil"),       8.25),
    ("MXFP6 E2M3",    lambda x: q_mx(x, "e2m3"),                    6.25),
    ("MXFP6 E3M2",    lambda x: q_mx(x, "e3m2"),                    6.25),
    ("MXFP4",         lambda x: q_mx(x, "e2m1"),                    4.25),
    ("MXFP4 ceil",    lambda x: q_mx(x, "e2m1", rule="ceil"),       4.25),
    ("FP4/16/E8M0",   lambda x: q_mx(x, "e2m1", bs=16, rule="ceil"), 4.5),
    ("FP4/32/E4M3",   lambda x: q_nvfp4(x, bs=32),                  4.25),
    ("NVFP4",         lambda x: q_nvfp4(x),                         4.5),
    ("NVFP4 no s_t",  lambda x: q_nvfp4(x, tensor_scale=False),     4.5),
]

# ---------------------------------------------------------------- data sets
def sar_operands(rng, lines=4, ns=1024, taps=256):
    """matched filter of Chapter 19 as a GEMM: Hankel windows of the echo times the chirp.
    Echo: five point targets spanning 40 dB plus receiver noise."""
    t = np.arange(taps)
    ph = np.pi * 0.5 * (t - taps / 2) ** 2 / taps
    h = np.exp(1j * ph)
    rows = []
    for _ in range(lines):
        x = (rng.standard_normal(ns) + 1j * rng.standard_normal(ns)) * 0.01
        for amp, pos in zip([1.0, 0.3, 0.1, 0.03, 0.01], rng.choice(ns - taps, 5, replace=False)):
            x[pos:pos + taps] += amp * h * np.exp(1j * rng.uniform(0, 2 * np.pi))
        no = ns - taps + 1
        W = np.lib.stride_tricks.sliding_window_view(x, taps)[:no]     # no x taps
        R = np.empty((no, 2 * taps)); R[:, 0::2] = W.real; R[:, 1::2] = W.imag
        rows.append(R)
    A = np.vstack(rows)
    A = A[: (A.shape[0] // 32) * 32]
    B = np.empty((2 * taps, 2))
    B[0::2, 0], B[1::2, 0] = h.real, h.imag        # re = xr hr + xi hi
    B[0::2, 1], B[1::2, 1] = -h.imag, h.real       # im = xi hr - xr hi
    return A, B

def datasets(rng, n=1024):
    g = lambda: rng.standard_normal((n, n))
    out = {}
    out["Gaussian"] = (g(), g())
    out["Uniform (matmul.cpp)"] = (rng.random((n, n)) - 0.5, rng.random((n, n)) - 0.5)
    A = g(); A[:, rng.choice(n, n // 100, replace=False)] *= 50.0    # 1 % outlier channels of A
    out["Outlier channels"] = (A, g())
    out["Student-t (3)"] = (rng.standard_t(3, (n, n)), rng.standard_t(3, (n, n)))
    out["Gaussian x 1e-4"] = (g() * 1e-4, g() * 1e-4)
    out["SAR matched filter"] = sar_operands(rng)
    return out

def main():
    prefix = sys.argv[1] if len(sys.argv) > 1 else "bw03_quant"
    rng = np.random.default_rng(20261125)
    ds = datasets(rng)
    res = {}
    with open(prefix + ".txt", "w") as f:
        f.write("relative Frobenius error of C = A B (float64 GEMM of dequantized operands)\n")
        f.write("element error of A: ||Q(A) - A||_F / ||A||_F ; quantization along K\n\n")
        for dname, (A, B) in ds.items():
            C = A @ B
            nc = np.linalg.norm(C)
            f.write(f"== {dname}: A {A.shape[0]}x{A.shape[1]}, B {B.shape[0]}x{B.shape[1]}\n")
            for fname, q, bits in FORMATS:
                Aq, Bq = q(A), q(B.T).T          # B is blocked along K (its columns)
                ea = np.linalg.norm(Aq - A) / np.linalg.norm(A)
                ec = np.linalg.norm(Aq @ Bq - C) / nc
                res[(dname, fname)] = ec
                f.write(f"  {fname:14s} {bits:5.2f} bit/elem   elem err(A) {ea:9.3e}   GEMM rel err {ec:9.3e}\n")
            f.write("\n")
    # pgfplots table: one row per data set, one column per format (GEMM error)
    keys = ["FP8 E4M3", "MXFP8 E4M3", "MXFP6 E2M3", "MXFP4", "MXFP4 ceil", "FP4/16/E8M0", "FP4/32/E4M3", "NVFP4"]
    with open(prefix + "_plot.dat", "w") as f:
        f.write("idx " + " ".join(k.replace(" ", "_").replace("/", "_") for k in keys) + "\n")
        for i, dname in enumerate(ds):
            f.write(f"{i} " + " ".join(f"{res[(dname, k)]:.4e}" for k in keys) + "\n")
    print(open(prefix + ".txt").read())

if __name__ == "__main__":
    main()
