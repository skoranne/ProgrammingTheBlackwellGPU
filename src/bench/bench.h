// bench.h : common support for the kernels of "Programming the Blackwell GPU".
// Every kernel is one source file.  g++ -fopenmp builds the CPU program,
// nvcc -x cu builds the GPU program; both run the same core function.
#pragma once
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

#ifdef __CUDACC__
#include <cuda_runtime.h>
#define HD __host__ __device__
#define CK(call)                                                              \
  do {                                                                        \
    cudaError_t e_ = (call);                                                  \
    if (e_ != cudaSuccess) {                                                  \
      fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_),     \
              __FILE__, __LINE__);                                            \
      exit(2);                                                                \
    }                                                                         \
  } while (0)
template <class T> static T *dev_alloc(size_t n) {
  T *p = nullptr;
  CK(cudaMalloc(&p, n * sizeof(T)));
  return p;
}
template <class T> static void to_dev(T *d, const T *h, size_t n) {
  CK(cudaMemcpy(d, h, n * sizeof(T), cudaMemcpyHostToDevice));
}
template <class T> static void to_host(T *h, const T *d, size_t n) {
  CK(cudaMemcpy(h, d, n * sizeof(T), cudaMemcpyDeviceToHost));
}
static void dev_sync() { CK(cudaDeviceSynchronize()); }
#else
#define HD
#endif

static double now() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}

static int nthreads() {
#ifdef _OPENMP
  return omp_get_max_threads();
#else
  return 1;
#endif
}

// 64-bit mixer (splitmix64 finaliser): the only random source in the suite,
// so that CPU and GPU programs see identical data.
HD static inline uint64_t mix64(uint64_t x) {
  x += 0x9E3779B97F4A7C15ull;
  x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;
  x = (x ^ (x >> 27)) * 0x94D049BB133111EBull;
  return x ^ (x >> 31);
}
HD static inline float unit_float(uint64_t x) {  // [0,1)
  return (float)(mix64(x) >> 40) * (1.0f / 16777216.0f);
}

// best wall time of `reps` runs of f()
template <class F> static double best_of(int reps, F f) {
  double best = 1e300;
  for (int r = 0; r < reps; r++) {
    double t = now();
    f();
    t = now() - t;
    if (t < best) best = t;
  }
  return best;
}

// One line per measurement.  `work` is the number of basic operations
// (unit says which), so that rate = work / seconds is comparable.
static void report(const char *kernel, const char *variant, double n,
                   double seconds, double work, const char *unit,
                   double check) {
#ifdef __CUDACC__
  int th = 0;
#else
  int th = nthreads();
#endif
  printf("RESULT kernel=%s variant=%s threads=%d n=%.0f seconds=%.6f "
         "work=%.6e unit=%s check=%.12e\n",
         kernel, variant, th, n, seconds, work, unit, check);
  fflush(stdout);
}

static long arg_or(int argc, char **argv, int i, long dflt) {
  return argc > i ? atol(argv[i]) : dflt;
}
