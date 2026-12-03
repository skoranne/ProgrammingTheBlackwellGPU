// gold_stdpar.cpp : the Gold correlation spectrum in ISO C++ only.
// The loop over all ordered pairs is one std::transform_reduce with the
// par_unseq policy; the reduction combines the five counters.  Nothing in the
// source names a GPU.
//   GPU : nvc++ -O3 -std=c++20 -stdpar=gpu       gold_stdpar.cpp -o gold_stdpar_gpu
//   CPU : nvc++ -O3 -std=c++20 -stdpar=multicore gold_stdpar.cpp -o gold_stdpar_mc
//         g++   -O3 -std=c++20 gold_stdpar.cpp [-ltbb]     (TBB backend if installed)
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <execution>
#include <numeric>
#include <ranges>
#include "gold.h"

struct Counts {
  unsigned long long c[5];
  Counts operator+(const Counts &o) const {
    Counts r;
    for (int s = 0; s < 5; s++) r.c[s] = c[s] + o.c[s];
    return r;
  }
};

int main(int argc, char **argv) {
  int n = argc > 1 ? atoi(argv[1]) : 10;
  int reps = argc > 2 ? atoi(argv[2]) : 3;
  GoldParams P;
  std::vector<uint64_t> D = gold_family(n, P);
  if (!P.n) return 1;
  const long npairs = (long)P.K * P.K;
  const uint64_t *Dp = D.data();
  auto pairs = std::views::iota(0L, npairs);
  Counts S{};
  double best = 1e300;
  for (int r = 0; r < reps; r++) {
    auto t0 = std::chrono::steady_clock::now();
    S = std::transform_reduce(std::execution::par_unseq, pairs.begin(), pairs.end(),
                              Counts{}, std::plus<>{}, [=](long p) {
                                unsigned cnt[5] = {0, 0, 0, 0, 0};
                                gold_pair(P, Dp, p, cnt);
                                return Counts{{cnt[0], cnt[1], cnt[2], cnt[3], cnt[4]}};
                              });
    std::chrono::duration<double> dt = std::chrono::steady_clock::now() - t0;
    best = std::min(best, dt.count());
  }
  bool ok = S.c[4] == 0 && S.c[3] == (unsigned long long)P.K;
  fprintf(stderr, "gold stdpar n=%d: %llu %llu %llu %llu %llu -> %s\n", P.n, S.c[0], S.c[1],
          S.c[2], S.c[3], S.c[4], ok ? "three-valued" : "NOT three-valued");
  printf("RESULT kernel=gold variant=stdpar lang=c++ threads=0 n=%d seconds=%.6f work=%.6e unit=correlations "
         "m1=%llu mt=%llu tm2=%llu peak=%llu other=%llu\n",
         P.n, best, (double)npairs * P.N, S.c[0], S.c[1], S.c[2], S.c[3], S.c[4]);
  return ok ? 0 : 3;
}
