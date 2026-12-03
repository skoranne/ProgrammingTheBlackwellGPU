# bw05_samples.py : time the reference kernels of the cuTile samples
# (~/OSS_DOWNLOADS/cutile-python/samples/MatMul.py and LayerNorm.py) on the GB10
# against cuBLAS / PyTorch.  The samples themselves only check correctness;
# this driver imports their kernels unchanged and times them.
# Usage: python bw05_samples.py [samples dir]
import os
import sys

import torch
import torch.nn.functional as F

from bw05_common import header, report, time_gpu

sd = sys.argv[1] if len(sys.argv) > 1 else os.path.expanduser("~/OSS_DOWNLOADS/cutile-python/samples")
sys.path.insert(0, sd)
import LayerNorm  # noqa: E402
import MatMul  # noqa: E402


def main():
    header("cuTile samples")
    torch.manual_seed(0)
    # MatMul.py: its wrapper picks 128x256x64 tiles for 2-byte types, 32x32x32 for fp32
    for n in (2048, 4096):
        for dt in (torch.float16, torch.bfloat16, torch.float32):
            A = torch.randn(n, n, device="cuda", dtype=dt)
            B = torch.randn(n, n, device="cuda", dtype=dt)
            torch.backends.cuda.matmul.allow_tf32 = dt == torch.float32
            ref = A @ B
            flops = 2.0 * n ** 3
            t = time_gpu(lambda: A @ B, reps=10, inner=3)
            report("sample_matmul", f"torch_{str(dt)[6:]}{'_tf32' if dt == torch.float32 else ''}",
                   n, t, flops, "flops", True)
            for pers in (False, True):
                C = MatMul.cutile_matmul(A, B, persistent=pers)
                e = ((C.float() - ref.float()).abs().max() / ref.float().abs().max()).item()
                t = time_gpu(lambda: MatMul.cutile_matmul(A, B, persistent=pers), reps=10, inner=3)
                report("sample_matmul", f"cutile_{str(dt)[6:]}{'_persistent' if pers else ''}", n, t,
                       flops, "flops", f"{e:.2e}")
            torch.backends.cuda.matmul.allow_tf32 = False
    # LayerNorm.py: forward kernel (one tile block per row, TILE_N = 1024) and forward+backward
    for (M, N) in ((4096, 4096), (8192, 8192)):
        dt = torch.bfloat16
        x = -2.3 + 0.5 * torch.randn(M, N, device="cuda", dtype=dt)
        w = torch.randn(N, device="cuda", dtype=dt)
        b = torch.randn(N, device="cuda", dtype=dt)
        eps = 1e-5
        y = LayerNorm.cutile_layer_norm(x, w, b, eps)
        yr = F.layer_norm(x, (N,), w, b, eps)
        e = (y.float() - yr.float()).abs().max().item()
        bytes_fwd = 2.0 * M * N * x.element_size()        # read x once, write y once (minimum)
        with torch.no_grad():
            t = time_gpu(lambda: LayerNorm.cutile_layer_norm(x, w, b, eps), reps=10, inner=5)
            report("sample_layernorm_fwd", "cutile", M * N, t, bytes_fwd, "bytes", f"maxerr={e:.2e}", M=M, N=N)
            t = time_gpu(lambda: F.layer_norm(x, (N,), w, b, eps), reps=10, inner=5)
            report("sample_layernorm_fwd", "torch", M * N, t, bytes_fwd, "bytes", True, M=M, N=N)
        xg = x.clone().requires_grad_(True)
        wg = w.clone().requires_grad_(True)
        bg = b.clone().requires_grad_(True)
        dy = 0.1 * torch.randn_like(x)

        def fb_cutile():
            LayerNorm.cutile_layer_norm(xg, wg, bg, eps).backward(dy)

        def fb_torch():
            F.layer_norm(xg, (N,), wg, bg, eps).backward(dy)
        t = time_gpu(fb_cutile, reps=5, inner=2)
        report("sample_layernorm_fwdbwd", "cutile", M * N, t, 5.0 * M * N * 2, "bytes", True, M=M, N=N)
        t = time_gpu(fb_torch, reps=5, inner=2)
        report("sample_layernorm_fwdbwd", "torch", M * N, t, 5.0 * M * N * 2, "bytes", True, M=M, N=N)


if __name__ == "__main__":
    main()
