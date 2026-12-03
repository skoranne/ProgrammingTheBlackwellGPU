// px09_cxx_neg.cu : what device code may not contain.  One construct per build:
//   nvcc -O3 -std=c++17 -DNEG=k px09_cxx_neg.cu -o neg
// The messages of nvcc 13.0.88 are collected in px09_cxx_neg.txt.
#include <cstdint>
#include <cstdio>
#include <typeinfo>
#include <vector>
#include <cuda_runtime.h>

#if NEG == 1  // exceptions
__device__ uint32_t f(uint32_t i) {
  try { if (i == 7) throw 1; } catch (int) { return 0; }
  return i;
}
#elif NEG == 2  // run-time type information
struct B { virtual ~B() {} };
struct D : B {};
__device__ uint32_t f(uint32_t i) {
  D d; B *b = &d;
  return typeid(*b) == typeid(D) ? i : 0;
}
#elif NEG == 3  // a standard container
__device__ uint32_t f(uint32_t i) {
  std::vector<uint32_t> v(4, i);
  return v[0];
}
#elif NEG == 4  // a function that is not a device function
uint32_t host_only(uint32_t i) { return i + 1; }
__device__ uint32_t f(uint32_t i) { return host_only(i); }
#elif NEG == 5  // static storage that is modified
__device__ uint32_t f(uint32_t i) {
  static uint32_t calls = 0;
  return i + calls++;
}
#elif NEG == 6  // recursion
__device__ uint32_t f(uint32_t i) { return i < 2 ? i : f(i - 1) + f(i - 2); }
#elif NEG == 7  // virtual call on an object built on the device
struct Shape { __device__ virtual uint32_t area(uint32_t s) const { return s; } };
struct Square : Shape { __device__ uint32_t area(uint32_t s) const override { return s * s; } };
__device__ uint32_t f(uint32_t i) {
  Square q; Shape p;
  const Shape *s = (i & 1) ? (const Shape *)&q : &p;
  return s->area(i & 15);
}
#elif NEG == 8  // long double
__device__ uint32_t f(uint32_t i) {
  long double x = (long double)i * 0.5L;
  return (uint32_t)x;
}
#elif NEG == 9  // pointer to a device function, taken in device code
__device__ uint32_t inc(uint32_t i) { return i + 1; }
__device__ uint32_t dbl(uint32_t i) { return 2 * i; }
__device__ uint32_t f(uint32_t i) {
  uint32_t (*g)(uint32_t) = (i & 1) ? inc : dbl;
  return g(i & 15);
}
#endif

__global__ void k(uint32_t *out, uint32_t n) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) out[i] = f(i & 15);
}

int main() {
  const uint32_t n = 1u << 16;
  uint32_t *d = nullptr;
  if (cudaMalloc(&d, n * sizeof(uint32_t)) != cudaSuccess) return 2;
  k<<<(n + 255) / 256, 256>>>(d, n);
  std::vector<uint32_t> h(n);
  cudaError_t e = cudaMemcpy(h.data(), d, n * sizeof(uint32_t), cudaMemcpyDeviceToHost);
  uint64_t s = 0;
  for (uint32_t x : h) s += x;
  printf("construct %d  runs: %s  checksum %llu\n", NEG, cudaGetErrorString(e),
         (unsigned long long)s);
  return 0;
}
