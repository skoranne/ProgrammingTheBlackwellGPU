// fft_common.h : the list of FFT cases shared by the cuFFT and the NVPL FFT
// benchmarks, so that both libraries run exactly the same transforms.
#pragma once
#include <vector>
#include <string>
#include <cmath>

struct FftCase {
  std::string kind;   // "c2c", "r2c", "z2z"
  int rank;           // 1, 2, 3
  long n[3];          // lengths (slowest first)
  long batch;
};

static inline long case_points(const FftCase &c) {
  long p = 1; for (int i = 0; i < c.rank; i++) p *= c.n[i]; return p;
}
// Conventional flop count: 5 N log2 N for a complex transform of N points,
// half of it for a real-to-complex transform.
static inline double case_flops(const FftCase &c) {
  double N = (double)case_points(c);
  double f = 5.0 * N * std::log2(N) * (double)c.batch;
  return c.kind == "r2c" ? 0.5 * f : f;
}
static inline std::string case_name(const FftCase &c) {
  std::string s;
  for (int i = 0; i < c.rank; i++) { if (i) s += "x"; s += std::to_string(c.n[i]); }
  return s;
}

static std::vector<FftCase> fft_cases(const std::string &set) {
  std::vector<FftCase> v;
  const long TOT = 1L << 24;               // points per batched 1D case (128 MiB complex float)
  if (set == "single" || set == "all")     // one large 1D transform
    for (int k = 10; k <= 26; k += 2) v.push_back({"c2c", 1, {1L << k, 0, 0}, 1});
  if (set == "batched" || set == "all") {  // many short 1D transforms, constant total size
    long ns[] = {64, 256, 1024, 4096, 16384, 65536, 1000, 4099, 6561};
    for (long n : ns) v.push_back({"c2c", 1, {n, 0, 0}, TOT / n});
    for (long n : ns) v.push_back({"r2c", 1, {n, 0, 0}, TOT / n});
    for (long n : ns) v.push_back({"z2z", 1, {n, 0, 0}, TOT / n});
  }
  if (set == "2d" || set == "all")
    for (long n = 256; n <= 8192; n *= 2) v.push_back({"c2c", 2, {n, n, 0}, 1});
  if (set == "3d" || set == "all")
    for (long n = 32; n <= 512; n *= 2) v.push_back({"c2c", 3, {n, n, n}, 1});
  return v;
}
