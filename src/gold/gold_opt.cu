// gold_opt.cu : three CUDA versions of the Gold correlation spectrum, for the
// profiling session of the book.  All three give the same five counts.
//   v0  one thread per ordered pair (a, b); words of a and windows of b read
//       from global memory for every shift (the kernel of gold.cpp)
//   v1  as v0, but the number of words W is a template parameter: the W words
//       of a are held in registers and the word loop is unrolled
//   v2  one block per sequence b: its doubled words are staged once in shared
//       memory, every thread of the block takes a different a; the window of b
//       is then a shared-memory read that all lanes of a warp share
// Build: nvcc -O3 -std=c++14 -arch=sm_121 gold_opt.cu -o gold_opt
// Usage: gold_opt [n=10] [reps=5] [version=all|0|1|2]
#include <chrono>
#include <cstdio>
#include <cstring>
#include <cuda_runtime.h>
#include "gold.h"

#define CK(x) do { cudaError_t e = (x); if (e != cudaSuccess) { \
  fprintf(stderr, "CUDA %s line %d\n", cudaGetErrorString(e), __LINE__); exit(2); } } while (0)

static double now() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}

__device__ __forceinline__ int classify(const GoldParams &P, int c) {
  return c == -1 ? 0 : c == -P.t ? 1 : c == P.t - 2 ? 2 : c == P.N ? 3 : 4;
}

// sum the five counters of a warp and add them with one atomic each
__device__ __forceinline__ void warp_flush(unsigned cnt[5], unsigned long long *tot) {
  for (int s = 0; s < 5; s++) {
    unsigned long long v = cnt[s];
    for (int off = 16; off > 0; off >>= 1) v += __shfl_down_sync(0xffffffffu, v, off);
    if ((threadIdx.x & 31) == 0 && v) atomicAdd(&tot[s], v);
  }
}

// ---------------------------------------------------------------- v0
__global__ void gold_v0(GoldParams P, const uint64_t *D, unsigned long long *tot) {
  long pair = (long)blockIdx.x * blockDim.x + threadIdx.x;
  unsigned cnt[5] = {0, 0, 0, 0, 0};
  if (pair < (long)P.K * P.K) gold_pair(P, D, pair, cnt);
  warp_flush(cnt, tot);
}

// ---------------------------------------------------------------- v1
template <int W>
__global__ void gold_v1(GoldParams P, const uint64_t *__restrict__ D, unsigned long long *tot) {
  long pair = (long)blockIdx.x * blockDim.x + threadIdx.x;
  unsigned cnt[5] = {0, 0, 0, 0, 0};
  if (pair < (long)P.K * P.K) {
    const uint64_t *a = D + (size_t)(pair / P.K) * P.W2;
    const uint64_t *b = D + (size_t)(pair % P.K) * P.W2;
    uint64_t ar[W];
#pragma unroll
    for (int w = 0; w < W; w++) ar[w] = a[w];
    ar[W - 1] &= P.lastmask;
    for (int k = 0; k < P.N; k++) {
      int ones = 0;
#pragma unroll
      for (int w = 0; w < W - 1; w++) ones += __popcll(ar[w] ^ gold_window(b, k, w));
      ones += __popcll((ar[W - 1] ^ gold_window(b, k, W - 1)) & P.lastmask);
      cnt[classify(P, P.N - 2 * ones)]++;
    }
  }
  warp_flush(cnt, tot);
}

// ---------------------------------------------------------------- v2
template <int W>
__global__ void gold_v2(GoldParams P, const uint64_t *__restrict__ D, unsigned long long *tot) {
  extern __shared__ uint64_t sb[];               // the doubled words of b
  int j = blockIdx.y;                             // b
  int i = blockIdx.x * blockDim.x + threadIdx.x;  // a
  for (int w = threadIdx.x; w < P.W2; w += blockDim.x) sb[w] = D[(size_t)j * P.W2 + w];
  __syncthreads();
  unsigned cnt[5] = {0, 0, 0, 0, 0};
  if (i < P.K) {
    uint64_t ar[W];
#pragma unroll
    for (int w = 0; w < W; w++) ar[w] = D[(size_t)i * P.W2 + w];
    ar[W - 1] &= P.lastmask;
    for (int k = 0; k < P.N; k++) {
      int ones = 0;
#pragma unroll
      for (int w = 0; w < W - 1; w++) ones += __popcll(ar[w] ^ gold_window(sb, k, w));
      ones += __popcll((ar[W - 1] ^ gold_window(sb, k, W - 1)) & P.lastmask);
      cnt[classify(P, P.N - 2 * ones)]++;
    }
  }
  warp_flush(cnt, tot);
}

// ---------------------------------------------------------------- host
template <int W>
static void launch(int v, const GoldParams &P, const uint64_t *dD, unsigned long long *dT) {
  const int bs = 128;
  long npairs = (long)P.K * P.K;
  if (v == 0) gold_v0<<<(unsigned)((npairs + bs - 1) / bs), bs>>>(P, dD, dT);
  if (v == 1) gold_v1<W><<<(unsigned)((npairs + bs - 1) / bs), bs>>>(P, dD, dT);
  if (v == 2) {
    dim3 grid((P.K + bs - 1) / bs, P.K);
    gold_v2<W><<<grid, bs, P.W2 * sizeof(uint64_t)>>>(P, dD, dT);
  }
}

static void run(int v, const GoldParams &P, const uint64_t *dD, unsigned long long *dT) {
  switch (P.W) {
    case 8:  launch<8>(v, P, dD, dT); break;    // n = 9
    case 16: launch<16>(v, P, dD, dT); break;   // n = 10
    case 32: launch<32>(v, P, dD, dT); break;   // n = 11
    default: if (v == 0) launch<1>(0, P, dD, dT);
             else { fprintf(stderr, "v%d needs n = 9, 10 or 11\n", v); exit(1); }
  }
}

int main(int argc, char **argv) {
  int n = argc > 1 ? atoi(argv[1]) : 10;
  int reps = argc > 2 ? atoi(argv[2]) : 5;
  const char *which = argc > 3 ? argv[3] : "all";
  GoldParams P;
  std::vector<uint64_t> D = gold_family(n, P);
  if (!P.n) return 1;
  uint64_t *dD;
  unsigned long long *dT;
  CK(cudaMalloc(&dD, D.size() * 8));
  CK(cudaMalloc(&dT, 5 * 8));
  CK(cudaMemcpy(dD, D.data(), D.size() * 8, cudaMemcpyHostToDevice));
  int rc = 0;
  for (int v = 0; v < 3; v++) {
    if (strcmp(which, "all") && atoi(which) != v) continue;
    unsigned long long S[5];
    double best = 1e300;
    for (int r = 0; r <= reps; r++) {             // r = 0 is a warm-up
      double t0 = now();
      CK(cudaMemset(dT, 0, 5 * 8));
      run(v, P, dD, dT);
      CK(cudaGetLastError());
      CK(cudaMemcpy(S, dT, 5 * 8, cudaMemcpyDeviceToHost));
      double t = now() - t0;
      if (r > 0 && t < best) best = t;
    }
    bool ok = S[4] == 0 && S[3] == (unsigned long long)P.K;
    rc |= !ok;
    printf("RESULT kernel=gold variant=cuda_v%d lang=c++ threads=0 n=%d seconds=%.6f work=%.6e unit=correlations "
           "m1=%llu mt=%llu tm2=%llu peak=%llu other=%llu\n",
           v, P.n, best, (double)P.K * P.K * P.N, S[0], S[1], S[2], S[3], S[4]);
  }
  return rc;
}
