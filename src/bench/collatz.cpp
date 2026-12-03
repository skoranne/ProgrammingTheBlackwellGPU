// collatz : length of the 3n+1 sequence for every start value below N
// (Chapter 10).  Data-dependent loop length: one GPU thread per start value.
#include "bench.h"

HD static inline uint32_t collatz_len(uint64_t n) {
  uint32_t s = 0;
  while (n != 1) {
    n = (n & 1) ? 3 * n + 1 : n >> 1;
    s++;
  }
  return s;
}

#ifdef __CUDACC__
__global__ void collatz_k(uint16_t *len, uint32_t n) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= 1 && i < n) len[i] = (uint16_t)collatz_len(i);
}
#endif

int main(int argc, char **argv) {
  uint32_t n = (uint32_t)arg_or(argc, argv, 1, 1L << 24);
  std::vector<uint16_t> len(n, 0);
  double t;
#ifdef __CUDACC__
  uint16_t *d = dev_alloc<uint16_t>(n);
  CK(cudaMemset(d, 0, n * sizeof(uint16_t)));
  int bs = 256;
  collatz_k<<<(n + bs - 1) / bs, bs>>>(d, n);
  dev_sync();
  t = best_of(3, [&] {
    collatz_k<<<(n + bs - 1) / bs, bs>>>(d, n);
    to_host(len.data(), d, n);
  });
  const char *v = "gpu";
#else
  t = best_of(2, [&] {
#pragma omp parallel for schedule(dynamic, 4096)
    for (long i = 1; i < (long)n; i++) len[i] = (uint16_t)collatz_len(i);
  });
  const char *v = "cpu";
#endif
  double total = 0;
  uint32_t best = 0;
  for (uint32_t i = 1; i < n; i++) {
    total += len[i];
    if (len[i] > len[best]) best = i;
  }
  fprintf(stderr, "collatz: longest below %u starts at %u (%u steps)\n", n,
          best, len[best]);
  report("collatz", v, n, t, total, "steps", total + best);
  return 0;
}
