// lower : convert a byte buffer to lower case (the "Hello World" of Chapter 8)
#include "bench.h"

HD static inline unsigned char lower1(unsigned char c) {
  return (unsigned char)(c | (((unsigned char)(c - 'A') < 26) ? 0x20 : 0));
}

#ifdef __CUDACC__
// one thread converts 8 bytes
__global__ void lower_k(unsigned char *p, size_t n) {
  size_t i = ((size_t)blockIdx.x * blockDim.x + threadIdx.x) * 8;
  if (i + 8 <= n)
    for (int k = 0; k < 8; k++) p[i + k] = lower1(p[i + k]);
}
#endif

int main(int argc, char **argv) {
  size_t n = (size_t)arg_or(argc, argv, 1, 1L << 27);
  std::vector<unsigned char> src(n), buf(n);
#pragma omp parallel for
  for (long i = 0; i < (long)n; i++) src[i] = (unsigned char)(32 + mix64(i) % 95);
  auto check = [&] {
    double s = 0;
    for (size_t i = 0; i < n; i += 1021) s += buf[i];
    return s;
  };
#ifdef __CUDACC__
  unsigned char *d = dev_alloc<unsigned char>(n);
  to_dev(d, src.data(), n);
  int bs = 256;
  unsigned grid = (unsigned)((n / 8 + bs - 1) / bs);
  lower_k<<<grid, bs>>>(d, n);
  dev_sync();
  double t = 1e300;
  for (int r = 0; r < 3; r++) {
    to_dev(d, src.data(), n);
    double t0 = now();
    lower_k<<<grid, bs>>>(d, n);
    dev_sync();
    t = std::min(t, now() - t0);
  }
  to_host(buf.data(), d, n);
  report("lower", "gpu", n, t, n, "bytes", check());
#else
  double t = 1e300;
  for (int r = 0; r < 3; r++) {
    memcpy(buf.data(), src.data(), n);
    double t0 = now();
#pragma omp parallel for
    for (long i = 0; i < (long)n; i++) buf[i] = lower1(buf[i]);
    t = std::min(t, now() - t0);
  }
  report("lower", "cpu", n, t, n, "bytes", check());
#endif
  return 0;
}
