// px09_cxx_limits.cpp : what a parallel algorithm may touch under -stdpar=gpu.
//   nvc++ -O3 -std=c++20 -stdpar=gpu [-gpu=mem:managed|mem:unified] -DCASE=k px09_cxx_limits.cpp
#include <algorithm>
#include <cstdio>
#include <execution>
#include <ranges>
#include <vector>

static double twice(double x) { return 2.0 * x; }
static double thrice(double x) { return 3.0 * x; }
static double table[1024];  // static storage

int main(int argc, char **) {
  const int n = 1024;
  auto idx = std::views::iota(0, n);
#if CASE == 1  // heap: the storage of a std::vector
  std::vector<double> v(n);
  double *p = v.data();
#elif CASE == 2  // stack: an automatic array
  double buf[1024];
  double *p = buf;
#elif CASE == 3  // static storage
  double *p = table;
#elif CASE == 4  // heap, and a call through a function pointer chosen at run time
  std::vector<double> v(n);
  double *p = v.data();
  double (*f)(double) = argc > 1 ? twice : thrice;
#endif
  std::for_each(std::execution::par_unseq, idx.begin(), idx.end(), [=](int i) {
#if CASE == 4
    p[i] = f((double)i);
#else
    p[i] = 2.0 * (double)i;
#endif
  });
  double s = 0;
  for (int i = 0; i < n; i++) s += p[i];
  std::printf("case %d: sum %.1f\n", CASE, s);
  return 0;
}
