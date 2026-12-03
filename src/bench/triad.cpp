// triad : a[i] = b[i] + s*c[i]   (memory bandwidth; Chapters 2-5)
// GPU build also measures host<->device copies and the cost of a kernel launch.
#include "bench.h"

#ifdef __CUDACC__
__global__ void triad_k(double *a, const double *b, const double *c, double s,
                        size_t n) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) a[i] = b[i] + s * c[i];
}
__global__ void empty_k() {}
#endif

int main(int argc, char **argv) {
  size_t n = (size_t)arg_or(argc, argv, 1, 1L << 25);
  const double s = 3.0;
  std::vector<double> a(n), b(n), c(n);
#pragma omp parallel for
  for (long i = 0; i < (long)n; i++) {
    a[i] = 0;
    b[i] = (double)(i & 1023);
    c[i] = (double)((i >> 3) & 255);
  }
  double bytes = 24.0 * n;
#ifdef __CUDACC__
  double *da = dev_alloc<double>(n), *db = dev_alloc<double>(n),
         *dc = dev_alloc<double>(n);
  to_dev(db, b.data(), n);  // first touch of the device buffers
  to_dev(dc, c.data(), n);
  double th2d = best_of(3, [&] { to_dev(db, b.data(), n); });
  int bs = 256;
  unsigned grid = (unsigned)((n + bs - 1) / bs);
  triad_k<<<grid, bs>>>(da, db, dc, s, n);
  dev_sync();
  double t = best_of(5, [&] {
    triad_k<<<grid, bs>>>(da, db, dc, s, n);
    dev_sync();
  });
  double td2h = best_of(3, [&] { to_host(a.data(), da, n); });
  // launch + synchronise an empty kernel
  for (int i = 0; i < 100; i++) empty_k<<<1, 1>>>();
  dev_sync();
  const int L = 2000;
  double tl = best_of(3, [&] {
    for (int i = 0; i < L; i++) {
      empty_k<<<1, 1>>>();
      dev_sync();
    }
  });
  double tq = best_of(3, [&] {
    for (int i = 0; i < L; i++) empty_k<<<1, 1>>>();
    dev_sync();
  });
  double chk = 0;
  for (size_t i = 0; i < n; i += 4097) chk += a[i];
  report("triad", "gpu", n, t, bytes, "bytes", chk);
  report("h2d", "gpu", n, th2d, 8.0 * n, "bytes", 0);
  report("d2h", "gpu", n, td2h, 8.0 * n, "bytes", 0);
  report("launch_sync", "gpu", L, tl, L, "launches", 0);
  report("launch_queue", "gpu", L, tq, L, "launches", 0);
#else
  double t = best_of(5, [&] {
#pragma omp parallel for
    for (long i = 0; i < (long)n; i++) a[i] = b[i] + s * c[i];
  });
  double chk = 0;
  for (size_t i = 0; i < n; i += 4097) chk += a[i];
  report("triad", "cpu", n, t, bytes, "bytes", chk);
  double tm = best_of(3, [&] { memcpy(c.data(), b.data(), 8 * n); });
  report("memcpy", "cpu", n, tm, 16.0 * n, "bytes", 0);
#endif
  return 0;
}
