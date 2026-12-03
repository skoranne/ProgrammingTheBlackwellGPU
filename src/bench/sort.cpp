// sort : 2^22 32-bit keys (Chapter 10).
// CPU : std::sort on one chunk per thread, then parallel merge rounds.
// GPU : bitonic sorting network, one kernel launch per (stage, pass).
#include "bench.h"

#ifdef __CUDACC__
__global__ void bitonic_k(uint32_t *a, uint32_t half, uint32_t j, uint32_t k) {
  uint32_t t = blockIdx.x * blockDim.x + threadIdx.x;
  if (t >= half) return;
  uint32_t i = ((t & ~(j - 1)) << 1) | (t & (j - 1));  // bit j of i is 0
  uint32_t l = i | j;
  uint32_t x = a[i], y = a[l];
  bool up = (i & k) == 0;
  if ((x > y) == up) {
    a[i] = y;
    a[l] = x;
  }
}
#endif

int main(int argc, char **argv) {
  int lg = (int)arg_or(argc, argv, 1, 22);
  uint32_t n = 1u << lg;
  std::vector<uint32_t> src(n), a(n);
  for (uint32_t i = 0; i < n; i++) src[i] = (uint32_t)mix64(i);
  double t = 1e300;
  int launches = 0;
#ifdef __CUDACC__
  uint32_t *d = dev_alloc<uint32_t>(n);
  int bs = 256;
  unsigned grid = (n / 2 + bs - 1) / bs;
  for (int r = 0; r < 4; r++) {
    to_dev(d, src.data(), n);
    dev_sync();
    double t0 = now();
    launches = 0;
    for (uint32_t k = 2; k <= n; k <<= 1)
      for (uint32_t j = k >> 1; j > 0; j >>= 1) {
        bitonic_k<<<grid, bs>>>(d, n / 2, j, k);
        launches++;
      }
    to_host(a.data(), d, n);
    if (r > 0) t = std::min(t, now() - t0);
  }
  const char *v = "gpu";
#else
  int T = nthreads(), chunks = 1;
  while (chunks < T) chunks <<= 1;
  uint32_t cs = n / chunks;
  for (int r = 0; r < 3; r++) {
    a = src;
    double t0 = now();
#pragma omp parallel for schedule(static, 1)
    for (int c = 0; c < chunks; c++)
      std::sort(a.begin() + (size_t)c * cs, a.begin() + (size_t)(c + 1) * cs);
    for (uint32_t w = cs; w < n; w <<= 1) {
#pragma omp parallel for schedule(static, 1)
      for (long lo = 0; lo < (long)n; lo += 2 * w)
        std::inplace_merge(a.begin() + lo, a.begin() + lo + w,
                           a.begin() + lo + 2 * w);
    }
    t = std::min(t, now() - t0);
  }
  const char *v = "cpu";
#endif
  bool ok = std::is_sorted(a.begin(), a.end());
  uint64_t h = 0;
  for (uint32_t i = 0; i < n; i += 257) h += (uint64_t)a[i] * (i | 1);
  if (!ok) fprintf(stderr, "sort: NOT SORTED\n");
  if (launches) fprintf(stderr, "sort: %d kernel launches\n", launches);
  report("sort", v, n, t, n, "keys", ok ? (double)(h >> 16) : -1.0);
  return 0;
}
