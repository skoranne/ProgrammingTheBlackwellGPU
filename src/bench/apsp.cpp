// apsp : Floyd-Warshall all-pairs shortest paths on a dense distance matrix
// (Chapter 11).  n^3 min-plus updates; the GPU version launches one kernel
// per pivot k.
#include "bench.h"

#ifdef __CUDACC__
__global__ void fw_k(float *d, int n, int k) {
  int j = blockIdx.x * blockDim.x + threadIdx.x;
  int i = blockIdx.y * blockDim.y + threadIdx.y;
  if (i < n && j < n) {
    float v = d[(size_t)i * n + k] + d[(size_t)k * n + j];
    if (v < d[(size_t)i * n + j]) d[(size_t)i * n + j] = v;
  }
}
#endif

int main(int argc, char **argv) {
  int n = (int)arg_or(argc, argv, 1, 2048);
  const float INF = 1e9f;
  std::vector<float> d((size_t)n * n, INF);
  for (int i = 0; i < n; i++) {
    d[(size_t)i * n + i] = 0;
    for (int e = 0; e < 8; e++) {
      uint64_t r = mix64((uint64_t)i * 8 + e);
      int j = (int)(r % n);
      float w = (float)(1 + (r >> 32) % 100);
      if (j != i && w < d[(size_t)i * n + j]) d[(size_t)i * n + j] = w;
    }
  }
  std::vector<float> src = d;
  double t;
#ifdef __CUDACC__
  float *dd = dev_alloc<float>((size_t)n * n);
  dim3 bs(32, 8), grid((n + 31) / 32, (n + 7) / 8);
  t = 1e300;
  for (int r = 0; r < 3; r++) {
    to_dev(dd, src.data(), (size_t)n * n);
    dev_sync();
    double t0 = now();
    for (int k = 0; k < n; k++) fw_k<<<grid, bs>>>(dd, n, k);
    to_host(d.data(), dd, (size_t)n * n);
    if (r > 0) t = std::min(t, now() - t0);
  }
  const char *v = "gpu";
#else
  t = 1e300;
  for (int r = 0; r < 2; r++) {
    d = src;
    double t0 = now();
#pragma omp parallel
    for (int k = 0; k < n; k++) {
      const float *dk = &d[(size_t)k * n];
#pragma omp for schedule(static)
      for (int i = 0; i < n; i++) {
        float *di = &d[(size_t)i * n];
        float dik = di[k];
#pragma omp simd
        for (int j = 0; j < n; j++) {
          float v = dik + dk[j];
          di[j] = v < di[j] ? v : di[j];
        }
      }
    }
    t = std::min(t, now() - t0);
  }
  const char *v = "cpu";
#endif
  double sum = 0;
  long reach = 0;
  for (float x : d)
    if (x < 1e8f) {
      sum += x;
      reach++;
    }
  fprintf(stderr, "apsp: n=%d reachable pairs=%ld mean distance=%.3f\n", n,
          reach, sum / reach);
  report("apsp", v, n, t, (double)n * n * n, "updates", sum);
  return 0;
}
