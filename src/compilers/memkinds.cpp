// memkinds.cpp : the same triad on four kinds of memory.
//   device  : cudaMalloc + cudaMemcpy from pageable host memory
//   pinned  : cudaMalloc + cudaMemcpy from page-locked host memory
//   managed : cudaMallocManaged, touched on the host, used on the device
//   mapped  : cudaHostAlloc(mapped), the device works in host memory (zero copy)
// Build: nvcc -O3 -std=c++11 -x cu memkinds.cpp -o memkinds
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cuda_runtime.h>
static double now() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}
__global__ void triad_k(double *a, const double *b, const double *c, double s, size_t n) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) a[i] = b[i] + s * c[i];
}
static void fill(double *b, double *c, size_t n) {
  for (size_t i = 0; i < n; i++) { b[i] = (double)(i & 1023); c[i] = (double)((i >> 3) & 255); }
}
static double chk(const double *a, size_t n) { double s = 0; for (size_t i = 0; i < n; i += 4097) s += a[i]; return s; }
#define RUN(da, db, dc) do { triad_k<<<grid, 256>>>(da, db, dc, 3.0, n); cudaDeviceSynchronize(); } while (0)
int main(int argc, char **argv) {
  size_t n = argc > 1 ? atol(argv[1]) : (1L << 25);
  unsigned grid = (unsigned)((n + 255) / 256);
  size_t bytes = n * sizeof(double);
  double t, t1, tk;
  { // device + pageable
    double *a = (double *)malloc(bytes), *b = (double *)malloc(bytes), *c = (double *)malloc(bytes);
    fill(b, c, n);
    double *da, *db, *dc; cudaMalloc(&da, bytes); cudaMalloc(&db, bytes); cudaMalloc(&dc, bytes);
    cudaMemcpy(db, b, bytes, cudaMemcpyHostToDevice);
    t = now(); cudaMemcpy(db, b, bytes, cudaMemcpyHostToDevice); cudaMemcpy(dc, c, bytes, cudaMemcpyHostToDevice); t1 = now() - t;
    RUN(da, db, dc); t = now(); RUN(da, db, dc); tk = now() - t;
    t = now(); cudaMemcpy(a, da, bytes, cudaMemcpyDeviceToHost); t = now() - t;
    printf("RESULT kind=device_pageable upload=%.6f kernel=%.6f download=%.6f check=%.6e\n", t1, tk, t, chk(a, n));
    cudaFree(da); cudaFree(db); cudaFree(dc); free(a); free(b); free(c);
  }
  { // device + pinned
    double *a, *b, *c; cudaHostAlloc(&a, bytes, cudaHostAllocDefault); cudaHostAlloc(&b, bytes, cudaHostAllocDefault); cudaHostAlloc(&c, bytes, cudaHostAllocDefault);
    fill(b, c, n);
    double *da, *db, *dc; cudaMalloc(&da, bytes); cudaMalloc(&db, bytes); cudaMalloc(&dc, bytes);
    cudaMemcpy(db, b, bytes, cudaMemcpyHostToDevice);
    t = now(); cudaMemcpy(db, b, bytes, cudaMemcpyHostToDevice); cudaMemcpy(dc, c, bytes, cudaMemcpyHostToDevice); t1 = now() - t;
    RUN(da, db, dc); t = now(); RUN(da, db, dc); tk = now() - t;
    t = now(); cudaMemcpy(a, da, bytes, cudaMemcpyDeviceToHost); t = now() - t;
    printf("RESULT kind=device_pinned upload=%.6f kernel=%.6f download=%.6f check=%.6e\n", t1, tk, t, chk(a, n));
    cudaFree(da); cudaFree(db); cudaFree(dc); cudaFreeHost(a); cudaFreeHost(b); cudaFreeHost(c);
  }
  { // managed
    double *a, *b, *c; cudaMallocManaged(&a, bytes); cudaMallocManaged(&b, bytes); cudaMallocManaged(&c, bytes);
    fill(b, c, n);
    t = now(); RUN(a, b, c); t1 = now() - t;           // first use on the device
    t = now(); RUN(a, b, c); tk = now() - t;           // steady state
    t = now(); double s = chk(a, n); t = now() - t;    // first use back on the host
    printf("RESULT kind=managed upload=%.6f kernel=%.6f download=%.6f check=%.6e\n", t1, tk, t, s);
    cudaFree(a); cudaFree(b); cudaFree(c);
  }
  { // mapped (zero copy)
    cudaSetDeviceFlags(cudaDeviceMapHost);
    double *a, *b, *c; int f = cudaHostAllocMapped;
    if (cudaHostAlloc(&a, bytes, f) != cudaSuccess) { printf("RESULT kind=mapped unavailable\n"); return 0; }
    cudaHostAlloc(&b, bytes, f); cudaHostAlloc(&c, bytes, f);
    fill(b, c, n);
    double *da, *db, *dc; cudaHostGetDevicePointer(&da, a, 0); cudaHostGetDevicePointer(&db, b, 0); cudaHostGetDevicePointer(&dc, c, 0);
    t = now(); RUN(da, db, dc); t1 = now() - t;
    t = now(); RUN(da, db, dc); tk = now() - t;
    t = now(); double s = chk(a, n); t = now() - t;
    printf("RESULT kind=mapped upload=%.6f kernel=%.6f download=%.6f check=%.6e\n", t1, tk, t, s);
  }
  return 0;
}
