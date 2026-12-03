// px01_execution_occupancy.cpp : what occupancy buys.  Three kernels are run
// with small blocks (32 or 64 threads) and a dynamic shared-memory request that nobody uses; the
// request only limits how many blocks (and so how many warps) fit on a
// streaming multiprocessor at the same time.
//   chase : 16 dependent random reads per thread in a 512 MB table (latency bound)
//   triad : a[i] = b[i] + s*c[i], 2^25 doubles (bandwidth bound)
//   merit : the merit search of Chapter 10, 64 sequences per thread (compute bound)
// Build: nvcc -O3 -std=c++14 -arch=sm_121 -x cu px01_execution_occupancy.cpp -o px01_occupancy
// Run:   ./px01_occupancy            (sweep)     ./px01_occupancy <kernel> <block> <bytes>   (one launch, for ncu)
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <cuda_runtime.h>
static double now() { using namespace std::chrono; return duration<double>(steady_clock::now().time_since_epoch()).count(); }
static uint64_t mix64(uint64_t x) {
  x += 0x9E3779B97F4A7C15ull; x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;
  x = (x ^ (x >> 27)) * 0x94D049BB133111EBull; return x ^ (x >> 31);
}
__global__ void chase_k(uint32_t *out, const uint32_t *tab, uint32_t mask, uint32_t n) {
  extern __shared__ char pad[];
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  uint32_t p = (i * 2654435761u) & mask;
  for (int k = 0; k < 16; k++) p = tab[p];
  out[i] = p;
}
__global__ void triad_k(double *a, const double *b, const double *c, double s, size_t n) {
  extern __shared__ char pad[];
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) a[i] = b[i] + s * c[i];
}
__device__ int energy(uint64_t s, int L) {
  int e = 0;
  for (int k = 1; k < L; k++) { uint64_t m = (1ull << (L - k)) - 1; int c = (L - k) - 2 * __popcll((s ^ (s >> k)) & m); e += c * c; }
  return e;
}
__global__ void merit_k(uint64_t *out, uint64_t nchunk, int L, int chunk) {
  extern __shared__ char pad[];
  uint64_t c = (uint64_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nchunk) return;
  uint64_t best = ~0ull;
  for (uint64_t s = c * chunk; s < (c + 1) * chunk; s++) { uint64_t v = ((uint64_t)energy(s, L) << 40) | s; if (v < best) best = v; }
  out[c] = best;
}
int main(int argc, char **argv) {
  const uint32_t TN = 1u << 27, CN = 1u << 22;     // table entries, chase threads
  const size_t N = 1ull << 25;                      // triad elements
  const int L = 27; const uint64_t nchunk = (1ull << (L - 1)) / 64;
  uint32_t *tab, *out; double *a, *b, *c; uint64_t *mo;
  cudaMalloc(&tab, (size_t)TN * 4); cudaMalloc(&out, (size_t)CN * 4);
  cudaMalloc(&a, N * 8); cudaMalloc(&b, N * 8); cudaMalloc(&c, N * 8); cudaMalloc(&mo, nchunk * 8);
  { std::vector<uint32_t> h(TN); for (uint32_t i = 0; i < TN; i++) h[i] = (uint32_t)(mix64(i) & (TN - 1)); cudaMemcpy(tab, h.data(), (size_t)TN * 4, cudaMemcpyHostToDevice); }
  cudaMemset(b, 0, N * 8); cudaMemset(c, 0, N * 8);
  // requests above 48 KB per block have to be allowed per kernel
  const int big = 99 * 1024;
  cudaError_t e1 = cudaFuncSetAttribute(chase_k, cudaFuncAttributeMaxDynamicSharedMemorySize, big);
  cudaError_t e2 = cudaFuncSetAttribute(triad_k, cudaFuncAttributeMaxDynamicSharedMemorySize, big);
  cudaError_t e3 = cudaFuncSetAttribute(merit_k, cudaFuncAttributeMaxDynamicSharedMemorySize, big);
  if (e1 || e2 || e3) { printf("cudaFuncSetAttribute: %s\n", cudaGetErrorString(e1 ? e1 : e2 ? e2 : e3)); return 1; }
  auto launch = [&](int which, int bs, size_t sm) {
    if (which == 0) chase_k<<<CN / bs, bs, sm>>>(out, tab, TN - 1, CN);
    if (which == 1) triad_k<<<(unsigned)(N / bs), bs, sm>>>(a, b, c, 3.0, N);
    if (which == 2) merit_k<<<(unsigned)(nchunk / bs), bs, sm>>>(mo, nchunk, L, 64);
  };
  const char *names[3] = {"chase", "triad", "merit"};
  if (argc > 3) {
    int which = !strcmp(argv[1], "chase") ? 0 : !strcmp(argv[1], "triad") ? 1 : 2;
    launch(which, atoi(argv[2]), (size_t)atol(argv[3])); cudaDeviceSynchronize();
    return 0;
  }
  // (block size, shared bytes requested, warps per SM this is meant to allow)
  const struct { int bs; size_t sm; int warps; } cfg[] = {
    {32, 99 * 1024, 1}, {32, 49152, 2}, {32, 33000, 3}, {32, 24576, 4}, {32, 16000, 6}, {32, 11776, 8},
    {32, 7400, 12}, {32, 5376, 16}, {32, 0, 24}, {64, 5376, 32}, {64, 0, 48}};
  for (int which = 0; which < 3; which++)
    for (auto &q : cfg) {
      launch(which, q.bs, q.sm); cudaError_t e = cudaDeviceSynchronize();
      if (e != cudaSuccess) { printf("launch failed sm=%zu: %s\n", q.sm, cudaGetErrorString(e)); return 1; }
      double best = 1e300;
      for (int r = 0; r < 9; r++) { double t = now(); launch(which, q.bs, q.sm); cudaDeviceSynchronize(); t = now() - t; if (t < best) best = t; }
      printf("RESULT exp=occupancy kernel=%s block=%d shared_bytes=%zu warps_per_sm=%d seconds=%.6f\n", names[which], q.bs, q.sm, q.warps, best);
    }
  return 0;
}
