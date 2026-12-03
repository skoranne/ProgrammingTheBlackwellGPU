// px10_sched.cpp : the collatz loop of the suite with schedule(runtime), and
// the cost of an empty parallel region and of a barrier.
// g++ -O3 -march=native -fopenmp px10_sched.cpp -o px10_sched
// OMP_SCHEDULE="dynamic,4096" OMP_NUM_THREADS=20 ./px10_sched
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <omp.h>
#include <vector>

static inline uint32_t collatz_len(uint64_t n) {
  uint32_t s = 0;
  while (n != 1) {
    n = (n & 1) ? 3 * n + 1 : n >> 1;
    s++;
  }
  return s;
}

int main(int argc, char **argv) {
  const long n = 1L << 24;
  std::vector<uint16_t> len(n, 0);
  const char *sch = getenv("OMP_SCHEDULE");
  double best = 1e300;
  std::vector<double> busy(omp_get_max_threads(), 0.0), bb;
  for (int rep = 0; rep < 3; rep++) {
    for (auto &x : busy) x = 0;
    double t = omp_get_wtime();
#pragma omp parallel
    {
      double t0 = omp_get_wtime();
#pragma omp for schedule(runtime) nowait
      for (long i = 1; i < n; i++) len[i] = (uint16_t)collatz_len(i);
      busy[omp_get_thread_num()] = omp_get_wtime() - t0;
    }
    t = omp_get_wtime() - t;
    if (t < best) { best = t; bb = busy; }
  }
  double total = 0;
  for (long i = 1; i < n; i++) total += len[i];
  double lo = 1e300, hi = 0;
  for (double x : bb) { if (x < lo) lo = x; if (x > hi) hi = x; }
  printf("RESULT kernel=sched_collatz schedule=%s threads=%d seconds=%.6f "
         "busy_min=%.6f busy_max=%.6f check=%.12e\n",
         sch ? sch : "(default)", omp_get_max_threads(), best, lo, hi, total);

  if (argc > 1) {  // fork-join and barrier cost
    const int R = 20000;
    double tf = 1e300, tb = 1e300;
    volatile long sink = 0;
    for (int rep = 0; rep < 5; rep++) {
      double t = omp_get_wtime();
      for (int r = 0; r < R; r++) {
#pragma omp parallel
        { sink = sink + 0; }
      }
      t = (omp_get_wtime() - t) / R;
      if (t < tf) tf = t;
      t = omp_get_wtime();
#pragma omp parallel
      for (int r = 0; r < R; r++) {
#pragma omp barrier
      }
      t = (omp_get_wtime() - t) / R;
      if (t < tb) tb = t;
    }
    printf("RESULT kernel=forkjoin threads=%d region_us=%.3f barrier_us=%.3f\n",
           omp_get_max_threads(), tf * 1e6, tb * 1e6);
  }
  return 0;
}
