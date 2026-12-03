// px10_omp_kernels.cpp : collatz and merit of the benchmark suite with
// directives.  Both sets of directives are in the source; the compiler flag
// selects one.
// nvc++ -O3 -mp=gpu  -Minfo=mp    px10_omp_kernels.cpp -o px10_omp_kernels
// nvc++ -O3 -acc=gpu -Minfo=accel px10_omp_kernels.cpp -o px10_acc_kernels
// g++   -O3 -march=native -fopenmp px10_omp_kernels.cpp -o px10_gcc_kernels  (host)
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

static double now() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}

#pragma omp declare target
#pragma acc routine seq
static inline uint32_t collatz_len(uint64_t n) {
  uint32_t s = 0;
  while (n != 1) {
    n = (n & 1) ? 3 * n + 1 : n >> 1;
    s++;
  }
  return s;
}

static const int CHUNK = 1024;
#pragma acc routine seq
static inline int energy(uint64_t s, int L) {
  int e = 0;
  for (int k = 1; k < L; k++) {
    uint64_t m = (1ull << (L - k)) - 1;
    int c = (L - k) - 2 * __builtin_popcountll((s ^ (s >> k)) & m);
    e += c * c;
  }
  return e;
}
#pragma acc routine seq
static inline uint64_t chunk_best(uint64_t c, int L) {
  uint64_t best = ~0ull;
  for (uint64_t s = c * CHUNK; s < (c + 1) * CHUNK; s++) {
    uint64_t v = ((uint64_t)energy(s, L) << 40) | s;
    if (v < best) best = v;
  }
  return best;
}
#pragma omp end declare target

int main(int argc, char **argv) {
  // --- collatz : 2^24 start values, kernel and download timed together ----
  const long n = argc > 1 ? atol(argv[1]) : 1L << 24;
  uint16_t *len = (uint16_t *)calloc(n, sizeof(uint16_t));
  double best = 1e300, bestk = 1e300;
#pragma omp target data map(alloc : len[0 : n])
#pragma acc data create(len[0 : n])
  for (int rep = 0; rep < 5; rep++) {
    double t = now();
#pragma omp target teams distribute parallel for
#pragma acc parallel loop
    for (long i = 1; i < n; i++) len[i] = (uint16_t)collatz_len(i);
    double tk = now() - t;
#pragma omp target update from(len[0 : n])
#pragma acc update self(len[0 : n])
    t = now() - t;
    if (t < best) best = t;
    if (tk < bestk) bestk = tk;
  }
  double total = 0;
  long lb = 0;
  for (long i = 1; i < n; i++) {
    total += len[i];
    if (len[i] > len[lb]) lb = i;
  }
  printf("RESULT kernel=dir_collatz seconds=%.6f kernel_only=%.6f check=%.12e\n", best, bestk, total + lb);

  // --- merit : L = 27, one device thread per chunk of 1024 sequences ------
  const int L = argc > 2 ? atoi(argv[2]) : 27;
  const long nchunk = (1L << (L - 1)) / CHUNK;
  uint64_t *out = (uint64_t *)calloc(nchunk, sizeof(uint64_t));
  best = bestk = 1e300;
#pragma omp target data map(alloc : out[0 : nchunk])
#pragma acc data create(out[0 : nchunk])
  for (int rep = 0; rep < 5; rep++) {
    double t = now();
#pragma omp target teams distribute parallel for
#pragma acc parallel loop
    for (long c = 0; c < nchunk; c++) out[c] = chunk_best(c, L);
    double tk = now() - t;
#pragma omp target update from(out[0 : nchunk])
#pragma acc update self(out[0 : nchunk])
    t = now() - t;
    if (t < best) best = t;
    if (tk < bestk) bestk = tk;
  }
  uint64_t bm = ~0ull;
  for (long c = 0; c < nchunk; c++) if (out[c] < bm) bm = out[c];
  printf("RESULT kernel=dir_merit seconds=%.6f kernel_only=%.6f check=%.12e\n", best, bestk, (double)bm);
  free(len); free(out);
  return 0;
}
