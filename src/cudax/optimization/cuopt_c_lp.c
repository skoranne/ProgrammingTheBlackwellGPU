/* cuopt_c_lp.c: the cuOpt C API on a transportation LP (or on an MPS file).
 *   ./cuopt_c_lp NS ND [method] [tol]   build an NS x ND transportation problem in memory
 *   ./cuopt_c_lp file.mps [method] [tol] read the problem from an MPS file
 * method: 0 concurrent, 1 PDLP, 2 dual simplex, 3 barrier.  Build: see build.sh. */
#include <cuopt/mathematical_optimization/cuopt_c.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#define CHECK(x) do { cuopt_int_t s_ = (x); if (s_ != CUOPT_SUCCESS) { \
  fprintf(stderr, "%s failed: %d\n", #x, (int)s_); exit(1); } } while (0)

static double urand(unsigned long long *s) {          /* xorshift64*, enough for a test problem */
  *s ^= *s >> 12; *s ^= *s << 25; *s ^= *s >> 27;
  return (double)((*s * 2685821657736338717ull) >> 11) * (1.0 / 9007199254740992.0);
}
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }

static cuOptOptimizationProblem transportation(int ns, int nd) {
  unsigned long long seed = 88172645463325252ull;
  cuopt_int_t n = ns * nd, m = ns + nd, nnz = 2 * n;
  double *px = malloc(sizeof(double) * 2 * (ns + nd)), *c = malloc(sizeof(double) * n);
  double *val = malloc(sizeof(double) * nnz), *rlo = malloc(sizeof(double) * m), *rhi = malloc(sizeof(double) * m);
  double *xlo = calloc(n, sizeof(double)), *xhi = malloc(sizeof(double) * n);
  cuopt_int_t *ptr = malloc(sizeof(cuopt_int_t) * (m + 1)), *col = malloc(sizeof(cuopt_int_t) * nnz);
  for (int i = 0; i < 2 * (ns + nd); i++) px[i] = urand(&seed);
  double dem = 0;
  for (int j = 0; j < nd; j++) { rlo[ns + j] = 10 + floor(91 * urand(&seed)); rhi[ns + j] = CUOPT_INFINITY; dem += rlo[ns + j]; }
  for (int i = 0; i < ns; i++) { rlo[i] = -CUOPT_INFINITY; rhi[i] = ceil(1.1 * dem / ns); }
  for (int i = 0; i < ns; i++)
    for (int j = 0; j < nd; j++) {
      double dx = px[2 * i] - px[2 * (ns + j)], dy = px[2 * i + 1] - px[2 * (ns + j) + 1];
      c[i * nd + j] = sqrt(dx * dx + dy * dy); xhi[i * nd + j] = CUOPT_INFINITY;
    }
  cuopt_int_t k = 0;                                   /* CSR: supply rows, then demand rows */
  for (int i = 0; i < ns; i++) { ptr[i] = k; for (int j = 0; j < nd; j++) { col[k] = i * nd + j; val[k++] = 1; } }
  for (int j = 0; j < nd; j++) { ptr[ns + j] = k; for (int i = 0; i < ns; i++) { col[k] = i * nd + j; val[k++] = 1; } }
  ptr[m] = k;
  char *type = malloc(n); memset(type, CUOPT_CONTINUOUS, n);
  cuOptOptimizationProblem P;
  CHECK(cuOptCreateRangedProblem(m, n, CUOPT_MINIMIZE, 0.0, c, ptr, col, val, rlo, rhi, xlo, xhi, type, &P));
  free(px); free(c); free(val); free(rlo); free(rhi); free(xlo); free(xhi); free(ptr); free(col); free(type);
  return P;                                            /* the problem object owns copies of the arrays */
}

int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s NS ND [method] [tol] | file.mps [method] [tol]\n", argv[0]); return 1; }
  int mps = strstr(argv[1], ".mps") != NULL, a = mps ? 2 : 3;
  const char *method = argc > a ? argv[a] : "1", *tol = argc > a + 1 ? argv[a + 1] : NULL;
  double t0 = now();
  cuOptOptimizationProblem P;
  if (mps) CHECK(cuOptReadProblem(argv[1], &P));
  else P = transportation(atoi(argv[1]), atoi(argv[2]));
  double t1 = now();

  cuOptSolverSettings S;
  CHECK(cuOptCreateSolverSettings(&S));
  CHECK(cuOptSetParameter(S, CUOPT_METHOD, method));
  CHECK(cuOptSetParameter(S, CUOPT_LOG_TO_CONSOLE, "false"));
  if (tol) {                                           /* one tolerance for all six PDLP criteria */
    const char *k[] = {CUOPT_ABSOLUTE_PRIMAL_TOLERANCE, CUOPT_RELATIVE_PRIMAL_TOLERANCE, CUOPT_ABSOLUTE_DUAL_TOLERANCE,
                       CUOPT_RELATIVE_DUAL_TOLERANCE, CUOPT_ABSOLUTE_GAP_TOLERANCE, CUOPT_RELATIVE_GAP_TOLERANCE};
    for (int i = 0; i < 6; i++) CHECK(cuOptSetParameter(S, k[i], tol));
  }
  for (int r = 0; r < 6; r++) {                        /* round 0 includes CUDA context creation */
    cuOptSolution X;
    double t2 = now();
    CHECK(cuOptSolve(P, S, &X));
    double t3 = now();
    cuopt_int_t st; cuopt_float_t obj, ts;
    CHECK(cuOptGetTerminationStatus(X, &st));
    CHECK(cuOptGetObjectiveValue(X, &obj));
    CHECK(cuOptGetSolveTime(X, &ts));
    printf("{\"api\":\"C\",\"round\":%d,\"build_s\":%.4f,\"wall_s\":%.4f,\"solver_s\":%.4f,"
           "\"status\":%d,\"obj\":%.10g}\n", r, t1 - t0, t3 - t2, ts, (int)st, obj);
    cuOptDestroySolution(&X);
  }
  cuOptDestroySolverSettings(&S);
  cuOptDestroyProblem(&P);
  return 0;
}
