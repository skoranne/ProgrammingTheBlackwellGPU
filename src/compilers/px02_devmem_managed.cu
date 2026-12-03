// px02_devmem_managed.cu : what the first use of a managed buffer costs, and
// what hints and prefetching change (chapter "Memory as the GPU Sees It").
// The triad of memkinds.cpp on three managed arrays of n doubles.
//   plain    : filled on the host, then used on the device, then read on the host
//   prefetch : the same with cudaMemPrefetchAsync to the device before the launch
//   advise   : preferred location = device set before the host fills the arrays
//   device   : never touched by the host before the first launch
// Build: nvcc -O3 -std=c++17 -arch=sm_121 px02_devmem_managed.cu -o px02_devmem_managed
// (CUDA 13 passes a cudaMemLocation to the hint and prefetch calls, older releases a device number)
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cuda_runtime.h>
#define CK(call) do { cudaError_t e_ = (call); if (e_ != cudaSuccess) { \
  fprintf(stderr, "CUDA error %s at line %d\n", cudaGetErrorString(e_), __LINE__); exit(2); } } while (0)
static double now() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}
__global__ void triad_k(double *a, const double *b, const double *c, double s, size_t n) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) a[i] = b[i] + s * c[i];
}
__global__ void fill_k(double *b, double *c, size_t n) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) { b[i] = (double)(i & 1023); c[i] = (double)((i >> 3) & 255); }
}
static void fill(double *b, double *c, size_t n) {
  for (size_t i = 0; i < n; i++) { b[i] = (double)(i & 1023); c[i] = (double)((i >> 3) & 255); }
}
static double chk(const double *a, size_t n) { double s = 0; for (size_t i = 0; i < n; i += 4097) s += a[i]; return s; }
static double sum_all(const double *a, size_t n) { double s = 0; for (size_t i = 0; i < n; i++) s += a[i]; return s; }
#define RUN(da, db, dc) do { triad_k<<<grid, 256>>>(da, db, dc, 3.0, n); CK(cudaDeviceSynchronize()); } while (0)

int main(int argc, char **argv) {
  const char *what = argc > 1 ? argv[1] : "plain";
  size_t n = argc > 2 ? atol(argv[2]) : (1L << 25);
  unsigned grid = (unsigned)((n + 255) / 256);
  size_t bytes = n * sizeof(double);
#if CUDART_VERSION >= 13000
  cudaMemLocation dev; dev.type = cudaMemLocationTypeDevice; dev.id = 0;
#define PREFETCH(p) cudaMemPrefetchAsync(p, bytes, dev, 0, 0)
#else
  int dev = 0;
#define PREFETCH(p) cudaMemPrefetchAsync(p, bytes, dev, 0)
#endif
  double t, t_fill, t_pre = 0, t_first, t_steady, t_host1, t_host2, t_back;
  { // make the context and compile the kernels outside the timings
    double *w; CK(cudaMalloc(&w, 4096)); triad_k<<<1, 256>>>(w, w, w, 0.0, 16); fill_k<<<1, 256>>>(w, w, 16);
    CK(cudaDeviceSynchronize()); cudaFree(w);
  }
  double *a, *b, *c;
  CK(cudaMallocManaged(&a, bytes)); CK(cudaMallocManaged(&b, bytes)); CK(cudaMallocManaged(&c, bytes));
  if (!strcmp(what, "advise")) {
    CK(cudaMemAdvise(a, bytes, cudaMemAdviseSetPreferredLocation, dev));
    CK(cudaMemAdvise(b, bytes, cudaMemAdviseSetPreferredLocation, dev));
    CK(cudaMemAdvise(c, bytes, cudaMemAdviseSetPreferredLocation, dev));
  }
  t = now();
  if (!strcmp(what, "device")) { fill_k<<<grid, 256>>>(b, c, n); CK(cudaDeviceSynchronize()); }
  else fill(b, c, n);
  t_fill = now() - t;
  if (!strcmp(what, "prefetch")) {
    t = now();
    CK(PREFETCH(a)); CK(PREFETCH(b));
    CK(PREFETCH(c)); CK(cudaDeviceSynchronize());
    t_pre = now() - t;
  }
  t = now(); RUN(a, b, c); t_first = now() - t;        // first use of all three arrays by a kernel
  t = now(); RUN(a, b, c); t_steady = now() - t;
  for (int r = 0; r < 3; r++) { t = now(); RUN(a, b, c); t = now() - t; if (t < t_steady) t_steady = t; }
  t = now(); double s = chk(a, n); t_host1 = now() - t;     // 8191 elements of a on the host
  t = now(); double s2 = sum_all(a, n); t_host2 = now() - t; // every element of a on the host
  t = now(); RUN(a, b, c); t_back = now() - t;          // the device again after the host has read a
  printf("RESULT kind=%s n=%zu fill=%.6f prefetch=%.6f first=%.6f steady=%.6f host_sample=%.6f host_all=%.6f device_again=%.6f check=%.6e sum=%.6e\n",
         what, n, t_fill, t_pre, t_first, t_steady, t_host1, t_host2, t_back, s, s2);
  cudaFree(a); cudaFree(b); cudaFree(c);
  { // reference: the same full read on ordinary host memory
    double *h = (double *)malloc(bytes); for (size_t i = 0; i < n; i++) h[i] = 1.0;
    t = now(); double s3 = sum_all(h, n); t = now() - t;
    printf("RESULT kind=host_reference host_all=%.6f sum=%.6e\n", t, s3); free(h);
  }
  return 0;
}
