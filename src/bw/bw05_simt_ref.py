# bw05_simt_ref.py : the book's SIMT kernels (src/bench/triad.cpp, pi.cpp,
# matmul.cpp: kernel text copied verbatim) compiled with NVRTC through CuPy and
# timed in the same process, with the same CUDA events, interleaved with the
# cuTile versions of bw05_triad.py / bw05_pi.py / bw05_matmul.py.  This removes
# the difference of harness (the bench programs time wall clock around
# cudaDeviceSynchronize) and of moment on the shared GB10.
# Usage: python bw05_simt_ref.py [rounds = 3]
import sys

import cupy as cp
import cuda.tile as ct
import torch

from bw05_common import header, report, time_gpu
from bw05_matmul import cutile_mm
from bw05_pi import pi_kernel
from bw05_triad import triad_kernel

SRC = r"""
extern "C" __global__ void triad_k(double *a, const double *b, const double *c, double s,
                        size_t n) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) a[i] = b[i] + s * c[i];
}
#define CHUNK (1 << 14)
__device__ static inline double chunk_sum(unsigned long long c, double h) {
  double s = 0;
  unsigned long long i0 = c * CHUNK;
  for (int i = 0; i < CHUNK; i++) {
    double x = ((double)(i0 + i) + 0.5) * h;
    s += 4.0 / (1.0 + x * x);
  }
  return s;
}
extern "C" __global__ void pi_k(double *out, unsigned int nchunk, double h) {
  unsigned int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c < nchunk) out[c] = chunk_sum(c, h);
}
#define TS 16
extern "C" __global__ void mm_tiled(const float *A, const float *B, float *C, int n) {
  __shared__ float sa[TS][TS], sb[TS][TS];
  int tx = threadIdx.x, ty = threadIdx.y;
  int j = blockIdx.x * TS + tx, i = blockIdx.y * TS + ty;
  float s = 0;
  for (int t = 0; t < n / TS; t++) {
    sa[ty][tx] = A[(size_t)i * n + t * TS + tx];
    sb[ty][tx] = B[(size_t)(t * TS + ty) * n + j];
    __syncthreads();
    for (int k = 0; k < TS; k++) s += sa[ty][k] * sb[k][tx];
    __syncthreads();
  }
  C[(size_t)i * n + j] = s;
}
"""


def main():
    rounds = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    header("SIMT reference vs cuTile, same process")
    mod = cp.RawModule(code=SRC, options=("--std=c++14",))
    triad_k, pi_k, mm_tiled = (mod.get_function(x) for x in ("triad_k", "pi_k", "mm_tiled"))
    stream = torch.cuda.current_stream()
    # data
    n = 1 << 25
    i = torch.arange(n, device="cuda", dtype=torch.int64)
    b = (i & 1023).to(torch.float64)
    c = ((i >> 3) & 255).to(torch.float64)
    a = torch.zeros(n, device="cuda", dtype=torch.float64)
    ca, cb, cc = cp.asarray(a), cp.asarray(b), cp.asarray(c)
    npi = 1 << 29
    nchunk = npi // (1 << 14)
    h = 1.0 / npi
    out_simt = torch.empty(nchunk, device="cuda", dtype=torch.float64)
    out_tile = torch.empty(npi // (1024 * 64), device="cuda", dtype=torch.float64)
    co = cp.asarray(out_simt)
    nm = 4096
    A = torch.rand(nm, nm, device="cuda") - 0.5
    B = torch.rand(nm, nm, device="cuda") - 0.5
    C = torch.empty_like(A)
    cA, cB, cC = cp.asarray(A), cp.asarray(B), cp.asarray(C)
    A16, B16 = A.half(), B.half()
    C16 = torch.empty_like(A16)
    for r in range(rounds):
        f = lambda: triad_k(((n + 255) // 256,), (256,), (ca, cb, cc, cp.float64(3.0), cp.uint64(n)))  # noqa: E731
        report("triad", "simt_nvrtc", n, time_gpu(f, reps=20), 24.0 * n, "bytes", r)
        f = lambda: ct.launch(stream, (n // 256, 1, 1), triad_kernel, (a, b, c, 3.0, 256))  # noqa: E731
        report("triad", "cutile_T256", n, time_gpu(f, reps=20), 24.0 * n, "bytes", r)
        f = lambda: pi_k(((nchunk + 127) // 128,), (128,), (co, cp.uint32(nchunk), cp.float64(h)))  # noqa: E731
        t = time_gpu(f, reps=5)
        report("pi", "simt_nvrtc", npi, t, float(npi), "points", f"{out_simt.sum().item() * h:.15f}")
        f = lambda: ct.launch(stream, (npi // (1024 * 64), 1, 1), pi_kernel, (out_tile, h, 1024, 64))  # noqa: E731
        t = time_gpu(f, reps=5)
        report("pi", "cutile_fp64_T1024_S64", npi, t, float(npi), "points", f"{out_tile.sum().item() * h:.15f}")
        f = lambda: mm_tiled((nm // 16, nm // 16), (16, 16), (cA, cB, cC, cp.int32(nm)))  # noqa: E731
        report("matmul", "simt_tiled16_fp32", nm, time_gpu(f, reps=3), 2.0 * nm ** 3, "flops", r)
        f = lambda: cutile_mm(A, B, C, 64, 64, 32, 0)  # noqa: E731
        report("matmul", "cutile_fp32_64x64x32", nm, time_gpu(f, reps=3), 2.0 * nm ** 3, "flops", r)
        f = lambda: cutile_mm(A, B, C, 128, 128, 32, 1)  # noqa: E731
        report("matmul", "cutile_tf32_128x128x32", nm, time_gpu(f, reps=3), 2.0 * nm ** 3, "flops", r)
        f = lambda: cutile_mm(A16, B16, C16, 128, 128, 64, 0)  # noqa: E731
        report("matmul", "cutile_fp16_128x128x64", nm, time_gpu(f, reps=3), 2.0 * nm ** 3, "flops", r)
        torch.backends.cuda.matmul.allow_tf32 = False
        f = lambda: torch.matmul(A, B, out=C)  # noqa: E731
        report("matmul", "cublas_fp32", nm, time_gpu(f, reps=3), 2.0 * nm ** 3, "flops", r)
        f = lambda: torch.matmul(A16, B16, out=C16)  # noqa: E731
        report("matmul", "cublas_fp16", nm, time_gpu(f, reps=3), 2.0 * nm ** 3, "flops", r)


if __name__ == "__main__":
    main()
