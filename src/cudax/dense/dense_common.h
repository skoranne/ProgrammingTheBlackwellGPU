// dense_common.h: error checks, timing and statistics shared by the dense-family programs
#pragma once
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <algorithm>
#include <cuda_runtime.h>

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { \
  fprintf(stderr, "CUDA %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); exit(1); } } while (0)
#define CB(x) do { int s_ = (int)(x); if (s_ != 0) { \
  fprintf(stderr, "status %d at %s:%d (%s)\n", s_, __FILE__, __LINE__, #x); exit(1); } } while (0)

struct Stats { double min, med; };
static inline Stats stats(std::vector<double> v) {
  std::sort(v.begin(), v.end());
  return { v.front(), v[v.size() / 2] };
}

// time f() on the device with events: one call to size the loop, then `iters` calls; returns seconds per call
template <class F> static double time_dev(F f, int iters) {
  cudaEvent_t a, b; CK(cudaEventCreate(&a)); CK(cudaEventCreate(&b));
  CK(cudaEventRecord(a)); for (int i = 0; i < iters; i++) f(); CK(cudaEventRecord(b));
  CK(cudaEventSynchronize(b)); float ms; CK(cudaEventElapsedTime(&ms, a, b));
  CK(cudaEventDestroy(a)); CK(cudaEventDestroy(b)); return ms * 1e-3 / iters;
}
// pick an iteration count so that one round lasts about `target` seconds
template <class F> static int calibrate(F f, double target = 0.1) {
  f(); CK(cudaDeviceSynchronize());
  double t = time_dev(f, 1);
  int it = (int)(target / std::max(t, 1e-7));
  return std::max(1, std::min(it, 200));
}

// deterministic uniform [-1,1) from an index (same on host and device)
__host__ __device__ static inline double urand(unsigned long long i, unsigned long long seed) {
  unsigned long long z = i * 0x9E3779B97F4A7C15ull + seed * 0xD1B54A32D192ED03ull;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; z ^= z >> 31;
  return (double)(z >> 11) * (2.0 / 9007199254740992.0) - 1.0;
}
__global__ static void fill_uniform(double* x, size_t n, unsigned long long seed) {
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
  if (i < n) x[i] = urand(i, seed);
}
static inline void fill_dev(double* x, size_t n, unsigned long long seed) {
  fill_uniform<<<(unsigned)((n + 255) / 256), 256>>>(x, n, seed); CK(cudaGetLastError());
}
