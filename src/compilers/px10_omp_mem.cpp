// px10_omp_mem.cpp : what the map clauses of the triad cost, piece by piece
// (Chapter "OpenMP and OpenACC").  Three arrays of 2^25 doubles (256 MB each).
// nvc++ -O3 -mp=gpu px10_omp_mem.cpp -o px10_omp_mem
// nvc++ -O3 -mp=gpu -gpu=mem:unified px10_omp_mem.cpp -o px10_omp_mem_unified
#include <cstdio>
#include <cstdlib>
#include <omp.h>

static double tick(double &t0) {
  double t = omp_get_wtime(), d = t - t0;
  t0 = t;
  return d;
}

int main() {
  const long m = 1L << 25;
  double *a = (double *)malloc(m * sizeof(double));
  double *b = (double *)malloc(m * sizeof(double));
  double *c = (double *)malloc(m * sizeof(double));
  for (long i = 0; i < m; i++) {
    b[i] = (double)(i & 1023);
    c[i] = (double)((i >> 3) & 255);
  }
  // start the device before anything is timed
  double w = 0;
#pragma omp target map(tofrom : w)
  w = 1;
  for (int round = 0; round < 3; round++) {
    double t0 = omp_get_wtime();
#pragma omp target enter data map(alloc : a[0 : m], b[0 : m], c[0 : m])
    double t_alloc = tick(t0);
#pragma omp target update to(b[0 : m], c[0 : m])
    double t_to = tick(t0);
#pragma omp target teams distribute parallel for
    for (long i = 0; i < m; i++) a[i] = b[i] + 3.0 * c[i];
    double t_k1 = tick(t0);
#pragma omp target teams distribute parallel for
    for (long i = 0; i < m; i++) a[i] = b[i] + 3.0 * c[i];
    double t_k2 = tick(t0);
#pragma omp target update from(a[0 : m])
    double t_from = tick(t0);
#pragma omp target exit data map(delete : a[0 : m], b[0 : m], c[0 : m])
    double t_del = tick(t0);
    double chk = 0;
    for (long i = 0; i < m; i += 4097) chk += a[i];
    printf("RESULT round=%d alloc=%.6f update_to=%.6f kernel1=%.6f kernel2=%.6f "
           "update_from=%.6f delete=%.6f check=%.15e\n",
           round, t_alloc, t_to, t_k1, t_k2, t_from, t_del, chk);
  }
  // the structured region of omp_target.cpp, entry and exit timed
  for (int round = 0; round < 3; round++) {
    double t0 = omp_get_wtime(), t_enter, t_k;
#pragma omp target data map(to : b[0 : m], c[0 : m]) map(from : a[0 : m])
    {
      t_enter = tick(t0);
#pragma omp target teams distribute parallel for
      for (long i = 0; i < m; i++) a[i] = b[i] + 3.0 * c[i];
      t_k = tick(t0);
    }
    double t_exit = tick(t0);
    printf("RESULT region round=%d enter=%.6f kernel=%.6f exit=%.6f\n", round, t_enter, t_k, t_exit);
  }
  // no data region at all: the target construct maps the arrays itself
  for (int round = 0; round < 3; round++) {
    double t0 = omp_get_wtime();
#pragma omp target teams distribute parallel for map(to : b[0 : m], c[0 : m]) map(from : a[0 : m])
    for (long i = 0; i < m; i++) a[i] = b[i] + 3.0 * c[i];
    printf("RESULT nomap round=%d total=%.6f\n", round, tick(t0));
  }
  free(a); free(b); free(c);
  return 0;
}
