// px10_omp_pi.cpp : the midpoint rule of omp_target.cpp with different numbers
// of teams and loop forms (Chapter "OpenMP and OpenACC").
// nvc++ -O3 -mp=gpu -Minfo=mp px10_omp_pi.cpp -o px10_omp_pi
#include <cstdio>
#include <omp.h>

static const long n = 1L << 29;
static const double h = 1.0 / (double)n;

template <class F> static void run(const char *name, long teams, F f) {
  double best = 1e300, s = 0;
  for (int rep = 0; rep < 7; rep++) {
    double t = omp_get_wtime();
    s = f();
    t = omp_get_wtime() - t;
    if (t < best) best = t;
  }
  printf("RESULT kernel=omp_pi_%s teams=%ld seconds=%.6f check=%.15e\n", name, teams, best, s * h);
}

int main() {
  // v0: as in omp_target.cpp, the runtime chooses the number of teams
  run("default", 0, [] {
    double s = 0;
#pragma omp target teams distribute parallel for reduction(+ : s)
    for (long i = 0; i < n; i++) {
      double x = ((double)i + 0.5) * h;
      s += 4.0 / (1.0 + x * x);
    }
    return s;
  });
  // v1: the number of teams (CUDA blocks) is given
  const long T[] = {48, 480, 4800, 16384, 65535, 262144, 1048576, 4194304};
  for (long nt : T)
    run("num_teams", nt, [nt] {
      double s = 0;
#pragma omp target teams distribute parallel for num_teams(nt) reduction(+ : s)
      for (long i = 0; i < n; i++) {
        double x = ((double)i + 0.5) * h;
        s += 4.0 / (1.0 + x * x);
      }
      return s;
    });
  // v2: the loop construct of OpenMP 5.0: the mapping is left to the compiler
  run("loop", 0, [] {
    double s = 0;
#pragma omp target teams loop reduction(+ : s)
    for (long i = 0; i < n; i++) {
      double x = ((double)i + 0.5) * h;
      s += 4.0 / (1.0 + x * x);
    }
    return s;
  });
  // v3: 32-bit loop counter, default teams
  run("int32", 0, [] {
    double s = 0;
    const int ni = (int)n;
#pragma omp target teams distribute parallel for reduction(+ : s)
    for (int i = 0; i < ni; i++) {
      double x = ((double)i + 0.5) * h;
      s += 4.0 / (1.0 + x * x);
    }
    return s;
  });
  // v4: 65535 teams of 256 threads
  run("teams65535_tl256", 65535, [] {
    double s = 0;
#pragma omp target teams distribute parallel for num_teams(65535) thread_limit(256) reduction(+ : s)
    for (long i = 0; i < n; i++) {
      double x = ((double)i + 0.5) * h;
      s += 4.0 / (1.0 + x * x);
    }
    return s;
  });
  return 0;
}
