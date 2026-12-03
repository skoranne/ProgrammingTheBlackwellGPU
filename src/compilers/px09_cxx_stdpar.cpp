// px09_cxx_stdpar.cpp : more kernels of the suite as ISO C++ parallel algorithms.
// GPU : nvc++ -O3 -std=c++20 -stdpar=gpu       px09_cxx_stdpar.cpp
// CPU : nvc++ -O3 -std=c++20 -stdpar=multicore px09_cxx_stdpar.cpp
// The core functions (mix64, collatz_len, energy, chunk_best) are those of
// bench.h, collatz.cpp and merit.cpp without the HD prefix.
#include <algorithm>
#include <bit>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <execution>
#include <limits>
#include <numeric>
#include <ranges>
#include <vector>

static double now() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}
static inline uint64_t mix64(uint64_t x) {
  x += 0x9E3779B97F4A7C15ull;
  x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;
  x = (x ^ (x >> 27)) * 0x94D049BB133111EBull;
  return x ^ (x >> 31);
}
static inline uint32_t collatz_len(uint64_t n) {
  uint32_t s = 0;
  while (n != 1) {
    n = (n & 1) ? 3 * n + 1 : n >> 1;
    s++;
  }
  return s;
}
static inline int energy(uint64_t s, int L) {
  int e = 0;
  for (int k = 1; k < L; k++) {
    uint64_t m = (1ull << (L - k)) - 1;
    int c = (L - k) - 2 * std::popcount((s ^ (s >> k)) & m);
    e += c * c;
  }
  return e;
}
static const int CHUNK = 1024;
static inline uint64_t chunk_best(uint64_t c, int L) {
  uint64_t best = ~0ull;
  for (uint64_t s = c * CHUNK; s < (c + 1) * CHUNK; s++) {
    uint64_t v = ((uint64_t)energy(s, L) << 40) | s;
    if (v < best) best = v;
  }
  return best;
}

static void sort_case(int lg) {
  const uint32_t n = 1u << lg;
  std::vector<uint32_t> src(n), a(n);
  for (uint32_t i = 0; i < n; i++) src[i] = (uint32_t)mix64(i);
  double ts = 1e300, tt = 1e300;
  uint64_t h = 0;
  bool ok = false;
  for (int r = 0; r < 4; r++) {
    std::copy(src.begin(), src.end(), a.begin());  // sequential, on the host
    double t0 = now();
    std::sort(std::execution::par, a.begin(), a.end());
    double t1 = now();
    h = 0;  // first host access to the sorted keys, as in sort.cpp
    for (uint32_t i = 0; i < n; i += 257) h += (uint64_t)a[i] * (i | 1);
    ok = std::is_sorted(a.begin(), a.end());
    double t2 = now();
    if (r > 0) { ts = std::min(ts, t1 - t0); tt = std::min(tt, t2 - t0); }
  }
  std::printf("RESULT kernel=cxx_sort n=%u seconds=%.6f check=%.12e\n", n, ts,
              ok ? (double)(h >> 16) : -1.0);
  std::printf("RESULT kernel=cxx_sort_hostcheck n=%u seconds=%.6f\n", n, tt);
}

int main() {
  sort_case(22);
  sort_case(26);

  // collatz : for_each over an index range, one element of len per index
  {
    const uint32_t n = 1u << 24;
    std::vector<uint16_t> len(n, 0);
    uint16_t *p = len.data();
    auto idx = std::views::iota(uint32_t(1), n);
    double best = 1e300;
    for (int r = 0; r < 4; r++) {
      double t0 = now();
      std::for_each(std::execution::par_unseq, idx.begin(), idx.end(),
                    [p](uint32_t i) { p[i] = (uint16_t)collatz_len(i); });
      double t = now() - t0;
      if (r > 0) best = std::min(best, t);
    }
    double total = 0;
    uint32_t bi = 0;
    for (uint32_t i = 1; i < n; i++) {
      total += len[i];
      if (len[i] > len[bi]) bi = i;
    }
    std::printf("RESULT kernel=cxx_collatz n=%u seconds=%.6f check=%.12e\n", n,
                best, total + bi);
  }

  // merit : transform_reduce with min over the chunks, no output array
  {
    const int L = 27;
    const uint64_t nchunk = (1ull << (L - 1)) / CHUNK;
    auto idx = std::views::iota(uint64_t(0), nchunk);
    double best = 1e300;
    uint64_t v = 0;
    for (int r = 0; r < 3; r++) {
      double t0 = now();
      v = std::transform_reduce(
          std::execution::par_unseq, idx.begin(), idx.end(),
          std::numeric_limits<uint64_t>::max(),
          [](uint64_t x, uint64_t y) { return x < y ? x : y; },
          [L](uint64_t c) { return chunk_best(c, L); });
      double t = now() - t0;
      if (r > 0) best = std::min(best, t);
    }
    std::printf("RESULT kernel=cxx_merit n=%d seconds=%.6f check=%.12e\n", L,
                best, (double)v);
  }
  return 0;
}
