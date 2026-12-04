/* sv_cpu.c: a plain OpenMP state-vector simulator for the Arm CPU of the GB10,
 * the hand-written CPU baseline of the quantum section (same circuit as the
 * CUDA-Q and cuStateVec runs).  The gate list comes from gates.py.
 *   gcc -O3 -mcpu=native -fopenmp -DREAL=float  sv_cpu.c -o sv_cpu_c64 -lm
 *   gcc -O3 -mcpu=native -fopenmp -DREAL=double sv_cpu.c -o sv_cpu_c128 -lm
 *   ./sv_cpu_c64 gates_n24.txt REPS        -> prints n, gates, best time, <Z0>
 * Gate file: first line "n ngates"; then per gate
 *   u q  re00 im00 re01 im01 re10 im10 re11 im11      (2x2 unitary on qubit q)
 *   cx c t                                            (controlled X)        */
#include <complex.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <omp.h>
#ifndef REAL
#define REAL double
#endif
typedef REAL _Complex cplx;
typedef struct { int kind, a, b; cplx m[4]; } gate;

static void apply_u(cplx *psi, long nq, int q, const cplx *m) {
  long half = 1L << (nq - 1), lo = (1L << q) - 1;
#pragma omp parallel for schedule(static)
  for (long i = 0; i < half; i++) {          /* index with bit q = 0 */
    long i0 = ((i & ~lo) << 1) | (i & lo), i1 = i0 | (1L << q);
    cplx x = psi[i0], y = psi[i1];
    psi[i0] = m[0] * x + m[1] * y;
    psi[i1] = m[2] * x + m[3] * y;
  }
}
static void apply_cx(cplx *psi, long nq, int c, int t) {
  long quarter = 1L << (nq - 2);
  int lo = c < t ? c : t, hi = c < t ? t : c;
#pragma omp parallel for schedule(static)
  for (long i = 0; i < quarter; i++) {       /* insert 0 at bits lo, hi */
    long j = ((i >> lo) << (lo + 1)) | (i & ((1L << lo) - 1));
    j = ((j >> hi) << (hi + 1)) | (j & ((1L << hi) - 1));
    long i0 = j | (1L << c), i1 = i0 | (1L << t);
    cplx tmp = psi[i0]; psi[i0] = psi[i1]; psi[i1] = tmp;
  }
}
int main(int argc, char **argv) {
  FILE *f = fopen(argv[1], "r"); int reps = argc > 2 ? atoi(argv[2]) : 3;
  long n, ng; if (fscanf(f, "%ld %ld", &n, &ng) != 2) return 1;
  gate *g = malloc(ng * sizeof(gate)); char kind[8];
  for (long k = 0; k < ng; k++) {
    if (fscanf(f, "%7s", kind) != 1) return 1;
    if (!strcmp(kind, "u")) {
      double v[8]; g[k].kind = 0;
      if (fscanf(f, "%d %lf %lf %lf %lf %lf %lf %lf %lf", &g[k].a, v, v+1, v+2, v+3, v+4, v+5, v+6, v+7) != 9) return 1;
      for (int e = 0; e < 4; e++) g[k].m[e] = v[2*e] + I * v[2*e+1];
    } else { g[k].kind = 1; if (fscanf(f, "%d %d", &g[k].a, &g[k].b) != 2) return 1; }
  }
  long N = 1L << n; cplx *psi = aligned_alloc(64, N * sizeof(cplx));
  double best = 1e30, z0 = 0;
  for (int r = 0; r < reps; r++) {
#pragma omp parallel for schedule(static)
    for (long i = 0; i < N; i++) psi[i] = 0;   /* first touch by the threads */
    psi[0] = 1;
    double t0 = omp_get_wtime();
    for (long k = 0; k < ng; k++)
      if (g[k].kind == 0) apply_u(psi, n, g[k].a, g[k].m); else apply_cx(psi, n, g[k].a, g[k].b);
    double s = 0;
#pragma omp parallel for reduction(+:s)
    for (long i = 0; i < N; i++) { double p = creal(psi[i]) * creal(psi[i]) + cimag(psi[i]) * cimag(psi[i]); s += (i & 1) ? -p : p; }
    double t = omp_get_wtime() - t0; if (t < best) best = t; z0 = s;
  }
  printf("{\"n\": %ld, \"gates\": %ld, \"bytes_per_amp\": %zu, \"threads\": %d, \"tmin\": %.6g, \"z0\": %.12g}\n",
         n, ng, sizeof(cplx), omp_get_max_threads(), best, z0);
  return 0;
}
