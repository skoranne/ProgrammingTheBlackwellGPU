// bw06_common.cuh : helpers shared by the bw06 GEMM step-by-step programs
// (Chapter "Matrix Multiplication on Blackwell, Step by Step").
// Every CUDA / cuBLAS call is checked; a failure prints file:line and exits.
#pragma once
#include <cuda_runtime.h>
#include <cuda_fp16.h>
#include <cuda_bf16.h>
#include <cuda_fp8.h>
#include <cublas_v2.h>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <vector>

#define CK(x)                                                                   \
  do {                                                                          \
    cudaError_t e_ = (x);                                                       \
    if (e_ != cudaSuccess) {                                                    \
      fprintf(stderr, "%s:%d CUDA error %s: %s\n", __FILE__, __LINE__, #x,      \
              cudaGetErrorString(e_));                                          \
      exit(2);                                                                  \
    }                                                                           \
  } while (0)
#define CB(x)                                                                   \
  do {                                                                          \
    cublasStatus_t s_ = (x);                                                    \
    if (s_ != CUBLAS_STATUS_SUCCESS) {                                          \
      fprintf(stderr, "%s:%d cuBLAS error %d: %s\n", __FILE__, __LINE__,        \
              (int)s_, #x);                                                     \
      exit(3);                                                                  \
    }                                                                           \
  } while (0)
#define KCHECK() CK(cudaGetLastError())

// deterministic values in [-1, 1)
static inline float hval(uint64_t i) {
  uint64_t z = i * 0x9E3779B97F4A7C15ull + 0x632BE59BD9B4E019ull;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBull;
  z ^= z >> 31;
  return (float)((z >> 40) * (1.0 / 16777216.0)) * 2.0f - 1.0f;
}

// time a launch: one warm-up, then the fastest of reps runs (cudaEvent, ms)
template <class F> static float time_best(int reps, F f) {
  cudaEvent_t a, b;
  CK(cudaEventCreate(&a));
  CK(cudaEventCreate(&b));
  f();
  KCHECK();
  CK(cudaDeviceSynchronize());
  float best = 1e30f;
  for (int r = 0; r < reps; r++) {
    CK(cudaEventRecord(a));
    f();
    CK(cudaEventRecord(b));
    CK(cudaEventSynchronize(b));
    KCHECK();
    float ms;
    CK(cudaEventElapsedTime(&ms, a, b));
    if (ms < best) best = ms;
  }
  CK(cudaEventDestroy(a));
  CK(cudaEventDestroy(b));
  return best;
}

// normwise relative error max|C-R| / max|R| (R = cuBLAS result); max|R| is
// kept in g_maxref and printed so that an all-zero result cannot pass
static double g_maxref = 0;
static double max_rel_err(const float *dC, const float *dR, size_t nn) {
  std::vector<float> c(nn), r(nn);
  CK(cudaMemcpy(c.data(), dC, nn * 4, cudaMemcpyDeviceToHost));
  CK(cudaMemcpy(r.data(), dR, nn * 4, cudaMemcpyDeviceToHost));
  double md = 0, mr = 0;
  for (size_t i = 0; i < nn; i++) {
    double d = fabs((double)c[i] - r[i]);
    if (!(d <= md)) md = d;  // also catches NaN
    if (fabs(r[i]) > mr) mr = fabs(r[i]);
  }
  g_maxref = mr;
  return md / (mr > 0 ? mr : 1);
}

// Block -> output tile.  Row-major order (bm = blockIdx.y, bn = blockIdx.x)
// when SWZ is false.  With SWZ the linear block index walks GROUP_M tile rows
// at a time ("grouped" or "swizzled" rasterization), so the blocks that run at
// the same time touch GROUP_M row panels of A and a few column panels of B
// instead of one row panel of A and ALL of B.
template <bool SWZ, int GROUP_M = 8>
__device__ __forceinline__ void tile_coords(int &bm, int &bn) {
  if constexpr (!SWZ) {
    bm = blockIdx.y; bn = blockIdx.x;
  } else {
    int pid = blockIdx.y * gridDim.x + blockIdx.x, nm = gridDim.y, nn = gridDim.x;
    int group = pid / (GROUP_M * nn), first = group * GROUP_M;
    int gsz = min(nm - first, GROUP_M);
    bm = first + (pid % (GROUP_M * nn)) % gsz;
    bn = (pid % (GROUP_M * nn)) / gsz;
  }
}
