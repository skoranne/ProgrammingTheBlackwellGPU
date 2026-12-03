// px09_cxx_std.cu : newer C++ in device code.  One feature per build:
//   nvcc -O3 -std=c++NN -DFEAT=k px09_cxx_std.cu -o feat
// Each variant fills out[i] on the device and prints a checksum.
#include <cstdint>
#include <cstdio>
#include <type_traits>
#include <cuda_runtime.h>

#if FEAT == 1 || FEAT == 7  // C++14: constexpr function with a loop builds a table
#if FEAT == 7
#define TQ __host__ __device__  // FEAT 7: the table builder is a device function too
#else
#define TQ
#endif
struct Table { uint8_t v[256]; };
TQ constexpr Table make_table() {
  Table t{};
  for (int i = 0; i < 256; i++) {
    int c = 0;
    for (int b = 0; b < 8; b++) c += (i >> b) & 1;
    t.v[i] = (uint8_t)c;
  }
  return t;
}
__device__ int popc8(uint32_t x) {
  static constexpr Table T = make_table();  // lives in the kernel's constant data
  return T.v[x & 255];
}
__global__ void k(uint32_t *out, uint32_t n) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) out[i] = popc8(i) + popc8(i >> 8);
}
#elif FEAT == 2  // C++14: generic lambda
__global__ void k(uint32_t *out, uint32_t n) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  auto sq = [](auto x) { return x * x; };
  if (i < n) out[i] = sq(i & 255u) + (uint32_t)sq(0.5f * (float)(i & 3u));
}
#elif FEAT == 3  // C++17: structured bindings
struct QR { uint32_t q, r; };
__device__ QR divmod(uint32_t a, uint32_t b) { return {a / b, a % b}; }
__global__ void k(uint32_t *out, uint32_t n) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  auto [q, r] = divmod(i, 7);
  out[i] = q + r;
}
#elif FEAT == 4  // C++17: if constexpr selects code per instantiation
template <class T> __device__ uint32_t half(T x) {
  if constexpr (std::is_integral<T>::value) return (uint32_t)(x >> 1);
  else return (uint32_t)(x * T(0.5));
}
__global__ void k(uint32_t *out, uint32_t n) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) out[i] = half(i) + half((float)(i & 1023u));
}
#elif FEAT == 5  // C++20: a concept constrains a device function template
template <class T> concept Unsigned = std::is_unsigned_v<T>;
template <Unsigned T> __device__ T rotl1(T x) {
  return (T)((x << 1) | (x >> (8 * sizeof(T) - 1)));
}
__global__ void k(uint32_t *out, uint32_t n) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) out[i] = rotl1(i) ^ rotl1((uint8_t)i);
}
#elif FEAT == 6  // libcudacxx: cuda::std::array, span and optional in device code
#include <cuda/std/array>
#include <cuda/std/optional>
#include <cuda/std/span>
__device__ cuda::std::optional<uint32_t> find7(cuda::std::span<const uint32_t> s) {
  for (uint32_t j = 0; j < s.size(); j++)
    if (s[j] % 7 == 0) return j;
  return cuda::std::nullopt;
}
__global__ void k(uint32_t *out, uint32_t n) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  cuda::std::array<uint32_t, 4> a{i + 1, i + 2, i + 3, i + 4};
  auto r = find7(cuda::std::span<const uint32_t>(a.data(), a.size()));
  out[i] = r.has_value() ? *r : 9u;
}
#endif

int main() {
  const uint32_t n = 1u << 20;
  uint32_t *d = nullptr;
  if (cudaMalloc(&d, n * sizeof(uint32_t)) != cudaSuccess) return 2;
  k<<<(n + 255) / 256, 256>>>(d, n);
  uint32_t *h = new uint32_t[n];
  if (cudaMemcpy(h, d, n * sizeof(uint32_t), cudaMemcpyDeviceToHost) != cudaSuccess) return 2;
  uint64_t s = 0;
  for (uint32_t i = 0; i < n; i++) s += h[i];
  printf("feature %d  __cplusplus=%ld  checksum %llu\n", FEAT, (long)__cplusplus,
         (unsigned long long)s);
  return 0;
}
