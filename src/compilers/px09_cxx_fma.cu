// px09_cxx_fma.cu : the same __host__ __device__ function evaluated on both
// sides.  Shows where bit-identical results end: floating-point contraction.
//   nvcc -O3 -std=c++17 px09_cxx_fma.cu -o fma            (default: -fmad=true)
//   nvcc -O3 -std=c++17 -fmad=false px09_cxx_fma.cu -o fma_off
//   add -Xcompiler -ffp-contract=off|fast to control the host compiler
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <vector>
#include <cuda_runtime.h>

__host__ __device__ inline double axpy1(double a, double x, double y) {
  return a * x + y;  // one multiply and one add, or one fused multiply-add
}
__host__ __device__ inline float dist(float dx, float dy, float dz) {
  return sqrtf(dx * dx + dy * dy + dz * dz);
}
static double unit(uint64_t i) {  // splitmix64 -> [0,1)
  uint64_t x = i + 0x9E3779B97F4A7C15ull;
  x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;
  x = (x ^ (x >> 27)) * 0x94D049BB133111EBull;
  x ^= x >> 31;
  return (double)(x >> 11) * (1.0 / 9007199254740992.0);
}

__global__ void k(double *o, float *of, const double *a, const double *x,
                  const double *y, uint32_t n) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  o[i] = axpy1(a[i], x[i], y[i]);
  of[i] = dist((float)a[i], (float)x[i], (float)y[i]);
}

// host evaluation, kept out of line so that the compiler sees no constants
__attribute__((noinline)) static void host_eval(double *o, float *of,
    const double *a, const double *x, const double *y, uint32_t n) {
  for (uint32_t i = 0; i < n; i++) {
    o[i] = axpy1(a[i], x[i], y[i]);
    of[i] = dist((float)a[i], (float)x[i], (float)y[i]);
  }
}

int main() {
  const uint32_t n = 1u << 20;
  std::vector<double> a(n), x(n), y(n), h(n), g(n);
  std::vector<float> hf(n), gf(n);
  for (uint32_t i = 0; i < n; i++) {
    a[i] = unit(2 * i);
    x[i] = unit(2 * i + 1);
    volatile double p = a[i] * x[i];  // the rounded product
    y[i] = -p;                        // so a*x + y is 0 if the product is rounded first
  }
  double *da, *dx, *dy, *d; float *df;
  cudaMalloc(&da, 8 * n); cudaMalloc(&dx, 8 * n); cudaMalloc(&dy, 8 * n);
  cudaMalloc(&d, 8 * n); cudaMalloc(&df, 4 * n);
  cudaMemcpy(da, a.data(), 8 * n, cudaMemcpyHostToDevice);
  cudaMemcpy(dx, x.data(), 8 * n, cudaMemcpyHostToDevice);
  cudaMemcpy(dy, y.data(), 8 * n, cudaMemcpyHostToDevice);
  k<<<(n + 255) / 256, 256>>>(d, df, da, dx, dy, n);
  cudaMemcpy(g.data(), d, 8 * n, cudaMemcpyDeviceToHost);
  cudaMemcpy(gf.data(), df, 4 * n, cudaMemcpyDeviceToHost);
  host_eval(h.data(), hf.data(), a.data(), x.data(), y.data(), n);
  uint32_t diff = 0, difff = 0, hz = 0, gz = 0, first = n;
  for (uint32_t i = 0; i < n; i++) {
    if (memcmp(&h[i], &g[i], 8)) { diff++; if (first == n) first = i; }
    if (memcmp(&hf[i], &gf[i], 4)) difff++;
    hz += h[i] == 0.0; gz += g[i] == 0.0;
  }
  printf("a*x+y : %u of %u results differ between host and device\n", diff, n);
  printf("        exact zeros: host %u, device %u\n", hz, gz);
  if (first < n)
    printf("        first difference at i=%u: host %.6e  device %.6e\n", first,
           h[first], g[first]);
  printf("sqrtf : %u of %u results differ between host and device\n", difff, n);
  return 0;
}
