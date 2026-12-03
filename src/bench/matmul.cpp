// matmul : C = A*B, single precision, n x n (Chapters 9, 13, 15).
// CPU  : i-k-j loop nest, OpenMP over rows, inner loop vectorised.
// GPU  : (1) one thread per element of C, (2) 16x16 tiles in shared memory,
//        (3) cuBLAS SGEMM when built with -DUSE_CUBLAS.
#include "bench.h"
#if defined(__CUDACC__) && defined(USE_CUBLAS)
#include <cublas_v2.h>
#endif

#ifdef __CUDACC__
__global__ void mm_naive(const float *A, const float *B, float *C, int n) {
  int j = blockIdx.x * blockDim.x + threadIdx.x;
  int i = blockIdx.y * blockDim.y + threadIdx.y;
  if (i >= n || j >= n) return;
  float s = 0;
  for (int k = 0; k < n; k++) s += A[(size_t)i * n + k] * B[(size_t)k * n + j];
  C[(size_t)i * n + j] = s;
}

#define TS 16
__global__ void mm_tiled(const float *A, const float *B, float *C, int n) {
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
#endif

int main(int argc, char **argv) {
  int n = (int)arg_or(argc, argv, 1, 1536);  // multiple of 16
  size_t nn = (size_t)n * n;
  std::vector<float> A(nn), B(nn), C(nn);
#pragma omp parallel for
  for (long i = 0; i < (long)nn; i++) {
    A[i] = unit_float(i) - 0.5f;
    B[i] = unit_float(i + nn) - 0.5f;
  }
  auto check = [&] {
    double s = 0;
    for (size_t i = 0; i < nn; i += 61) s += (double)C[i] * C[i];
    return s;
  };
  double flops = 2.0 * n * (double)n * n;
#ifdef __CUDACC__
  float *dA = dev_alloc<float>(nn), *dB = dev_alloc<float>(nn),
        *dC = dev_alloc<float>(nn);
  to_dev(dA, A.data(), nn);
  to_dev(dB, B.data(), nn);
  dim3 bs(TS, TS), grid(n / TS, n / TS);
  double t = best_of(2, [&] {
    mm_naive<<<grid, bs>>>(dA, dB, dC, n);
    dev_sync();
  });
  to_host(C.data(), dC, nn);
  report("matmul", "gpu", n, t, flops, "flops", check());
  t = best_of(3, [&] {
    mm_tiled<<<grid, bs>>>(dA, dB, dC, n);
    dev_sync();
  });
  to_host(C.data(), dC, nn);
  report("matmul", "gpu_tiled", n, t, flops, "flops", check());
#ifdef USE_CUBLAS
  cublasHandle_t hd;
  if (cublasCreate(&hd) != CUBLAS_STATUS_SUCCESS) return 3;
  const float one = 1, zero = 0;
  // row-major C = A*B is column-major C' = B'*A'
  auto gemm = [&] {
    cublasSgemm(hd, CUBLAS_OP_N, CUBLAS_OP_N, n, n, n, &one, dB, n, dA, n,
                &zero, dC, n);
    dev_sync();
  };
  gemm();
  t = best_of(5, gemm);
  to_host(C.data(), dC, nn);
  report("matmul", "gpu_cublas", n, t, flops, "flops", check());
  cublasDestroy(hd);
#endif
#else
  double t = best_of(2, [&] {
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; i++) {
      float *c = &C[(size_t)i * n];
      for (int j = 0; j < n; j++) c[j] = 0;
      for (int k = 0; k < n; k++) {
        float a = A[(size_t)i * n + k];
        const float *b = &B[(size_t)k * n];
#pragma omp simd
        for (int j = 0; j < n; j++) c[j] += a * b[j];
      }
    }
  });
  report("matmul", "cpu", n, t, flops, "flops", check());
#endif
  return 0;
}
