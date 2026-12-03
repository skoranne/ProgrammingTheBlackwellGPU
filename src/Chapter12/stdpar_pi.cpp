// stdpar_pi.cpp : the pi kernel with the C++ standard library only.
// GPU : nvc++ -O3 -std=c++20 -stdpar=gpu stdpar_pi.cpp
// CPU : nvc++ -O3 -std=c++20 -stdpar=multicore stdpar_pi.cpp
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <execution>
#include <numeric>
#include <ranges>
#include <vector>

int main() {
  const std::int64_t n = std::int64_t(1) << 29;
  const double h = 1.0 / double(n);
  auto idx = std::views::iota(std::int64_t(0), n);
  double best = 1e300, s = 0;
  for (int rep = 0; rep < 3; rep++) {
    auto t0 = std::chrono::steady_clock::now();
    s = std::transform_reduce(std::execution::par_unseq, idx.begin(), idx.end(),
                              0.0, std::plus<double>(), [h](std::int64_t i) {
                                double x = (double(i) + 0.5) * h;
                                return 4.0 / (1.0 + x * x);
                              });
    std::chrono::duration<double> dt = std::chrono::steady_clock::now() - t0;
    best = std::min(best, dt.count());
  }
  std::printf("RESULT kernel=cxx_pi seconds=%.6f check=%.15e\n", best, s * h);

  // triad with std::transform over two vectors
  const std::size_t m = std::size_t(1) << 25;
  std::vector<double> a(m), b(m, 1.0), c(m, 2.0);
  best = 1e300;
  for (int rep = 0; rep < 5; rep++) {
    auto t0 = std::chrono::steady_clock::now();
    std::transform(std::execution::par_unseq, b.begin(), b.end(), c.begin(),
                   a.begin(), [](double x, double y) { return x + 3.0 * y; });
    std::chrono::duration<double> dt = std::chrono::steady_clock::now() - t0;
    best = std::min(best, dt.count());
  }
  std::printf("RESULT kernel=cxx_triad seconds=%.6f check=%.15e\n", best, a[m / 2]);
  return 0;
}
