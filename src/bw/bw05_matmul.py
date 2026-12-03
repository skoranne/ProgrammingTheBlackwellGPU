# bw05_matmul.py : C = A*B of src/bench/matmul.cpp in cuTile, against cuBLAS
# (through torch.matmul) and a Triton kernel of the same structure.
# One tile block computes a TM x TN tile of C; it walks along K in steps of TK,
# loads a TM x TK tile of A and a TK x TN tile of B, and accumulates with
# ct.mma into a float32 (float64 for FP64) accumulator tile.
# Usage: python bw05_matmul.py [n list = 1536,4096,8192] [dtype list]
import sys

import cuda.tile as ct
import torch

from bw05_common import header, report, time_gpu

ConstInt = ct.Constant[int]


@ct.kernel
def mm_kernel(A, B, C, TM: ConstInt, TN: ConstInt, TK: ConstInt, TF32: ConstInt):
    bm = ct.bid(0)
    bn = ct.bid(1)
    nk = ct.num_tiles(A, axis=1, shape=(TM, TK))
    acc_t = ct.float64 if A.dtype == ct.float64 else ct.float32
    acc = ct.full((TM, TN), 0, dtype=acc_t)
    for k in range(nk):
        a = ct.load(A, index=(bm, k), shape=(TM, TK))
        b = ct.load(B, index=(k, bn), shape=(TK, TN))
        if TF32:
            a = a.astype(ct.tfloat32)
            b = b.astype(ct.tfloat32)
        acc = ct.mma(a, b, acc)
    ct.store(C, index=(bm, bn), tile=acc.astype(C.dtype))


@ct.kernel
def mm_kernel_grouped(A, B, C, TM: ConstInt, TN: ConstInt, TK: ConstInt, TF32: ConstInt,
                      GROUP: ConstInt):
    """As mm_kernel, but a 1-D grid is mapped to C tiles in groups of GROUP block
    rows, so that blocks running at the same time share tiles of A and of B in L2."""
    pid = ct.bid(0)
    nbm = ct.cdiv(A.shape[0], TM)
    nbn = ct.cdiv(B.shape[1], TN)
    per_group = GROUP * nbn
    first_bm = (pid // per_group) * GROUP
    gsize = min(nbm - first_bm, GROUP)
    bm = first_bm + (pid % per_group) % gsize
    bn = (pid % per_group) // gsize
    nk = ct.num_tiles(A, axis=1, shape=(TM, TK))
    acc = ct.full((TM, TN), 0, dtype=ct.float32)
    for k in range(nk):
        a = ct.load(A, index=(bm, k), shape=(TM, TK))
        b = ct.load(B, index=(k, bn), shape=(TK, TN))
        if TF32:
            a = a.astype(ct.tfloat32)
            b = b.astype(ct.tfloat32)
        acc = ct.mma(a, b, acc)
    ct.store(C, index=(bm, bn), tile=acc.astype(C.dtype))


def cutile_mm(A, B, C, TM, TN, TK, tf32, group=0):
    n = A.shape[0]
    if group:
        ct.launch(torch.cuda.current_stream(), ((n // TM) * (n // TN), 1, 1), mm_kernel_grouped,
                  (A, B, C, TM, TN, TK, int(tf32), group))
        return
    grid = (n // TM, n // TN, 1)
    ct.launch(torch.cuda.current_stream(), grid, mm_kernel, (A, B, C, TM, TN, TK, int(tf32)))


# ---------------------------------------------------------------- Triton
try:
    import triton
    import triton.language as tl

    @triton.jit
    def mm_triton(A, B, C, n, BM: tl.constexpr, BN: tl.constexpr, BK: tl.constexpr,
                  TF32: tl.constexpr):
        pm = tl.program_id(0)
        pn = tl.program_id(1)
        rm = pm * BM + tl.arange(0, BM)
        rn = pn * BN + tl.arange(0, BN)
        rk = tl.arange(0, BK)
        acc = tl.zeros((BM, BN), dtype=tl.float32)
        for k in range(0, n, BK):
            a = tl.load(A + rm[:, None] * n + (k + rk)[None, :])
            b = tl.load(B + (k + rk)[:, None] * n + rn[None, :])
            acc = tl.dot(a, b, acc, input_precision="tf32" if TF32 else "ieee")
        tl.store(C + rm[:, None] * n + rn[None, :], acc.to(C.dtype.element_ty))

    @triton.jit
    def mm_triton_grouped(A, B, C, n, BM: tl.constexpr, BN: tl.constexpr, BK: tl.constexpr,
                          TF32: tl.constexpr, GROUP: tl.constexpr):
        pid = tl.program_id(0)
        nbm = n // BM
        nbn = n // BN
        per_group = GROUP * nbn
        first_bm = (pid // per_group) * GROUP
        gsize = min(nbm - first_bm, GROUP)
        pm = first_bm + (pid % per_group) % gsize
        pn = (pid % per_group) // gsize
        rm = pm * BM + tl.arange(0, BM)
        rn = pn * BN + tl.arange(0, BN)
        rk = tl.arange(0, BK)
        acc = tl.zeros((BM, BN), dtype=tl.float32)
        for k in range(0, n, BK):
            a = tl.load(A + rm[:, None] * n + (k + rk)[None, :])
            b = tl.load(B + (k + rk)[:, None] * n + rn[None, :])
            acc = tl.dot(a, b, acc, input_precision="tf32" if TF32 else "ieee")
        tl.store(C + rm[:, None] * n + rn[None, :], acc.to(C.dtype.element_ty))

    def triton_mm(A, B, C, BM, BN, BK, tf32, warps=4, stages=3, group=0):
        n = A.shape[0]
        if group:
            mm_triton_grouped[((n // BM) * (n // BN),)](A, B, C, n, BM=BM, BN=BN, BK=BK, TF32=tf32,
                                                         GROUP=group, num_warps=warps, num_stages=stages)
            return
        mm_triton[(n // BM, n // BN)](A, B, C, n, BM=BM, BN=BN, BK=BK, TF32=tf32,
                                       num_warps=warps, num_stages=stages)
except ImportError:  # pragma: no cover
    triton = None


CONFIGS = {  # dtype -> list of (TM, TN, TK, tf32[, group])
    "fp16": [(64, 64, 32, 0), (128, 128, 32, 0), (128, 128, 64, 0), (128, 256, 64, 0),
             (128, 128, 64, 0, 8), (128, 128, 32, 0, 8)],
    "bf16": [(128, 128, 32, 0), (128, 128, 64, 0), (128, 128, 64, 0, 8)],
    "tf32": [(64, 64, 32, 1), (128, 128, 32, 1), (128, 128, 32, 1, 8)],
    "fp32": [(32, 32, 32, 0), (64, 64, 32, 0)],
    "fp64": [(32, 32, 16, 0), (64, 64, 16, 0)],
}
TORCH_T = {"fp16": torch.float16, "bf16": torch.bfloat16, "tf32": torch.float32,
           "fp32": torch.float32, "fp64": torch.float64}


def main():
    ns = [int(x) for x in sys.argv[1].split(",")] if len(sys.argv) > 1 else [1536, 4096, 8192]
    only = sys.argv[3] if len(sys.argv) > 3 else ""  # substring filter on the cuTile variant
    dts = sys.argv[2].split(",") if len(sys.argv) > 2 else ["fp16", "bf16", "tf32", "fp32", "fp64"]
    header("matmul")
    g = torch.Generator(device="cuda").manual_seed(1)
    for n in ns:
        for dt in dts:
            if dt == "fp64" and n > 4096:
                continue
            tt = TORCH_T[dt]
            A = (torch.rand(n, n, device="cuda", generator=g, dtype=torch.float32) - 0.5).to(tt)
            B = (torch.rand(n, n, device="cuda", generator=g, dtype=torch.float32) - 0.5).to(tt)
            C = torch.empty(n, n, device="cuda", dtype=tt)
            ref = A.double() @ B.double()
            flops = 2.0 * n ** 3

            def err(X):
                return f"{(X.double() - ref).abs().max().item() / ref.abs().max().item():.2e}"

            # cuBLAS (torch.matmul); tf32 allowed only for the tf32 row
            torch.backends.cuda.matmul.allow_tf32 = (dt == "tf32")
            f = lambda: torch.matmul(A, B, out=C)  # noqa: E731
            f()
            t = time_gpu(f, reps=10, inner=3 if n <= 4096 else 1)
            report("matmul", f"cublas_{dt}", n, t, flops, "flops", err(C))
            torch.backends.cuda.matmul.allow_tf32 = False
            for cfg in CONFIGS[dt]:
                TM, TN, TK, tf = cfg[:4]
                grp = cfg[4] if len(cfg) > 4 else 0
                if n % TM or n % TN or n % TK:
                    continue
                if only and only not in f"{TM}x{TN}x{TK}" + (f"_g{grp}" if grp else ""):
                    continue
                try:
                    f = lambda: cutile_mm(A, B, C, TM, TN, TK, tf, grp)  # noqa: E731
                    f()
                    torch.cuda.synchronize()
                    e = err(C)
                    t = time_gpu(f, reps=10, inner=3 if n <= 4096 else 1)
                    report("matmul", f"cutile_{dt}_{TM}x{TN}x{TK}" + (f"_g{grp}" if grp else ""), n, t, flops, "flops", e)
                except Exception as ex:  # noqa: BLE001
                    print(f"FAIL cutile {dt} {TM}x{TN}x{TK}: {type(ex).__name__}: {str(ex)[:300]}")
            if triton is not None and dt in ("fp16", "bf16", "tf32", "fp32"):
                for (BM, BN, BK, grp) in ((128, 128, 32, 0), (128, 128, 64, 0), (64, 64, 32, 0),
                                          (128, 128, 32, 8), (128, 128, 64, 8)):
                    if dt in ("tf32", "fp32") and BK == 64:
                        continue
                    if only and only not in f"{BM}x{BN}x{BK}" + (f"_g{grp}" if grp else ""):
                        continue
                    try:
                        f = lambda: triton_mm(A, B, C, BM, BN, BK, dt == "tf32" or False, group=grp)  # noqa: E731
                        f()
                        torch.cuda.synchronize()
                        e = err(C)
                        t = time_gpu(f, reps=10, inner=3 if n <= 4096 else 1)
                        report("matmul", f"triton_{dt}_{BM}x{BN}x{BK}" + (f"_g{grp}" if grp else ""), n, t, flops, "flops", e)
                    except Exception as ex:  # noqa: BLE001
                        print(f"FAIL triton {dt} {BM}x{BN}x{BK}: {type(ex).__name__}: {str(ex)[:300]}")
            del A, B, C, ref
            torch.cuda.empty_cache()


if __name__ == "__main__":
    main()
