// cccl_common.h : timing, data generation and checking helpers for the CCCL experiments
// (section "The CUDA C++ Core Libraries" of the CUDA-X chapter).
#pragma once
#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#ifndef CCCL_CPU_ONLY
#include <cuda_runtime.h>

#define CK(call)                                                                       \
  do {                                                                                 \
    cudaError_t e_ = (call);                                                           \
    if (e_ != cudaSuccess) {                                                           \
      fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__,    \
              __LINE__);                                                               \
      exit(2);                                                                         \
    }                                                                                  \
  } while (0)
#endif

static inline double now_s() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}

// splitmix64, the same mixer as src/bench/bench.h
static inline uint64_t mix64(uint64_t x) {
  x += 0x9e3779b97f4a7c15ull;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
  return x ^ (x >> 31);
}

// min and median of a vector of times
static inline void minmed(std::vector<double> v, double &mn, double &md) {
  std::sort(v.begin(), v.end());
  mn = v.front();
  md = v[v.size() / 2];
}

// order-independent fingerprint of a multiset of keys
template <class K> struct Fingerprint {
  uint64_t sum = 0, x = 0, h = 0;
  void add(K k) {
    sum += (uint64_t)k;
    x ^= (uint64_t)k;
    h += mix64((uint64_t)k);
  }
  bool operator==(const Fingerprint &o) const { return sum == o.sum && x == o.x && h == o.h; }
};
template <class K> static Fingerprint<K> fingerprint(const K *a, size_t n) {
  Fingerprint<K> f;
  for (size_t i = 0; i < n; i++) f.add(a[i]);
  return f;
}
