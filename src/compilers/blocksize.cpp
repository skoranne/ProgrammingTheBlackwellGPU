// blocksize.cpp : one kernel (the merit search of Chapter 10), every block size.
// Build: nvcc -O3 -std=c++11 -x cu blocksize.cpp -o blocksize
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cuda_runtime.h>
static double now() { using namespace std::chrono; return duration<double>(steady_clock::now().time_since_epoch()).count(); }
__device__ int energy(uint64_t s, int L) {
  int e = 0;
  for (int k = 1; k < L; k++) { uint64_t m = (1ull << (L - k)) - 1; int c = (L - k) - 2 * __popcll((s ^ (s >> k)) & m); e += c * c; }
  return e;
}
__global__ void merit_k(uint64_t *out, uint64_t nchunk, int L, int chunk) {
  uint64_t c = (uint64_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (c >= nchunk) return;
  uint64_t best = ~0ull;
  for (uint64_t s = c * chunk; s < (c + 1) * chunk; s++) { uint64_t v = ((uint64_t)energy(s, L) << 40) | s; if (v < best) best = v; }
  out[c] = best;
}
int main() {
  const int L = 27; const uint64_t nseq = 1ull << (L - 1);
  // block size sweep at 1024 sequences per thread
  for (int bs = 1; bs <= 1024; bs *= 2) {
    uint64_t nchunk = nseq / 1024; uint64_t *d; cudaMalloc(&d, nchunk * 8);
    unsigned grid = (unsigned)((nchunk + bs - 1) / bs);
    merit_k<<<grid, bs>>>(d, nchunk, L, 1024); cudaDeviceSynchronize();
    double best = 1e300;
    for (int r = 0; r < 3; r++) { double t = now(); merit_k<<<grid, bs>>>(d, nchunk, L, 1024); cudaDeviceSynchronize(); t = now() - t; if (t < best) best = t; }
    printf("RESULT sweep=blocksize value=%d blocks=%u seconds=%.6f\n", bs, grid, best); cudaFree(d);
  }
  // granularity sweep at block size 128: sequences per thread
  for (int chunk = 1; chunk <= (1 << 20); chunk *= 4) {
    uint64_t nchunk = nseq / chunk; uint64_t *d; cudaMalloc(&d, nchunk * 8);
    unsigned grid = (unsigned)((nchunk + 127) / 128);
    merit_k<<<grid, 128>>>(d, nchunk, L, chunk); cudaDeviceSynchronize();
    double best = 1e300;
    for (int r = 0; r < 3; r++) { double t = now(); merit_k<<<grid, 128>>>(d, nchunk, L, chunk); cudaDeviceSynchronize(); t = now() - t; if (t < best) best = t; }
    printf("RESULT sweep=granularity value=%d threads=%llu seconds=%.6f\n", chunk, (unsigned long long)nchunk, best); cudaFree(d);
  }
  return 0;
}
