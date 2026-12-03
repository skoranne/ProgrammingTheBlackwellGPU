// merit : exhaustive search for the binary sequence of length L with the
// lowest aperiodic autocorrelation energy E = sum_k C_k^2 (merit factor
// F = L^2 / 2E, Chapter 10).  Sequences are bit strings; C_k is a popcount.
#include "bench.h"

HD static inline int popc64(uint64_t x) {
#ifdef __CUDA_ARCH__
  return __popcll(x);
#else
  return __builtin_popcountll(x);
#endif
}

HD static inline int energy(uint64_t s, int L) {
  int e = 0;
  for (int k = 1; k < L; k++) {
    uint64_t m = (1ull << (L - k)) - 1;
    int c = (L - k) - 2 * popc64((s ^ (s >> k)) & m);
    e += c * c;
  }
  return e;
}

static const int CHUNK = 1024;  // sequences per GPU thread / per CPU task

// best (energy << 40 | sequence) of one chunk
HD static inline uint64_t chunk_best(uint64_t c, int L) {
  uint64_t best = ~0ull;
  for (uint64_t s = c * CHUNK; s < (c + 1) * CHUNK; s++) {
    uint64_t v = ((uint64_t)energy(s, L) << 40) | s;
    if (v < best) best = v;
  }
  return best;
}

#ifdef __CUDACC__
__global__ void merit_k(uint64_t *out, uint64_t nchunk, int L) {
  uint64_t c = (uint64_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (c < nchunk) out[c] = chunk_best(c, L);
}
#endif

int main(int argc, char **argv) {
  int L = (int)arg_or(argc, argv, 1, 27);
  uint64_t nseq = 1ull << (L - 1);  // top bit fixed: s and ~s are equivalent
  uint64_t nchunk = nseq / CHUNK;
  std::vector<uint64_t> out(nchunk);
  double t;
#ifdef __CUDACC__
  uint64_t *d = dev_alloc<uint64_t>(nchunk);
  int bs = 128;
  unsigned grid = (unsigned)((nchunk + bs - 1) / bs);
  t = best_of(2, [&] {
    merit_k<<<grid, bs>>>(d, nchunk, L);
    to_host(out.data(), d, nchunk);
  });
  const char *v = "gpu";
#else
  t = best_of(2, [&] {
#pragma omp parallel for schedule(static)
    for (long c = 0; c < (long)nchunk; c++) out[c] = chunk_best(c, L);
  });
  const char *v = "cpu";
#endif
  uint64_t best = ~0ull;
  for (uint64_t x : out) best = std::min(best, x);
  int E = (int)(best >> 40);
  fprintf(stderr, "merit: L=%d  E=%d  F=%.4f  sequence=0x%llx\n", L, E,
          (double)L * L / (2.0 * E),
          (unsigned long long)(best & ((1ull << 40) - 1)));
  report("merit", v, L, t, (double)nseq * (L - 1), "lags", (double)best);
  return 0;
}
