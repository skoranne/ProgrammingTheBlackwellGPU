// pi : midpoint rule for the integral of 4/(1+x^2) on [0,1] in double
// precision (Chapter 13).  The interval is cut into chunks; one chunk is one
// GPU thread or one iteration of the OpenMP loop.
#include "bench.h"

static const int CHUNK = 1 << 14;

HD static inline double chunk_sum(uint64_t c, double h) {
  double s = 0;
  uint64_t i0 = c * CHUNK;
  for (int i = 0; i < CHUNK; i++) {
    double x = ((double)(i0 + i) + 0.5) * h;
    s += 4.0 / (1.0 + x * x);
  }
  return s;
}

#ifdef __CUDACC__
__global__ void pi_k(double *out, uint32_t nchunk, double h) {
  uint32_t c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c < nchunk) out[c] = chunk_sum(c, h);
}
#endif

int main(int argc, char **argv) {
  int lg = (int)arg_or(argc, argv, 1, 29);
  uint64_t n = 1ull << lg;
  uint32_t nchunk = (uint32_t)(n / CHUNK);
  double h = 1.0 / (double)n;
  std::vector<double> out(nchunk);
  double t;
#ifdef __CUDACC__
  double *d = dev_alloc<double>(nchunk);
  int bs = 128;
  pi_k<<<(nchunk + bs - 1) / bs, bs>>>(d, nchunk, h);
  dev_sync();
  t = best_of(3, [&] {
    pi_k<<<(nchunk + bs - 1) / bs, bs>>>(d, nchunk, h);
    to_host(out.data(), d, nchunk);
  });
  const char *v = "gpu";
#else
  t = best_of(2, [&] {
#pragma omp parallel for schedule(static)
    for (long c = 0; c < (long)nchunk; c++) out[c] = chunk_sum(c, h);
  });
  const char *v = "cpu";
#endif
  double s = 0;
  for (double x : out) s += x;
  double pi = s * h;
  fprintf(stderr, "pi: %.15f  error %.3e\n", pi, pi - M_PI);
  report("pi", v, (double)n, t, (double)n, "points", pi);
  return 0;
}
