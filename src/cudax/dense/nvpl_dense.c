/* nvpl_dense.c: the Arm CPU baseline with NVPL BLAS/LAPACK on the same matrices as gemm_prec.cu and
 * cusolver_bench.cu (identical generator): DGEMM/SGEMM, LU, Cholesky, QR, symmetric eigensolver, SVD.
 * Build: see build.sh (gcc -O3 -fopenmp ... -l:libnvpl_blas_lp64_gomp.so.0 ...); threads from OMP_NUM_THREADS. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <omp.h>
#include <nvpl_blas_cblas.h>
#include <nvpl_lapack.h>

static double urand(unsigned long long i, unsigned long long seed) {   /* same as dense_common.h */
  unsigned long long z = i * 0x9E3779B97F4A7C15ull + seed * 0xD1B54A32D192ED03ull;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; z ^= z >> 31;
  return (double)(z >> 11) * (2.0 / 9007199254740992.0) - 1.0;
}
static int cmp(const void* a, const void* b) { double x = *(double*)a, y = *(double*)b; return x < y ? -1 : x > y; }
static void report(const char* nm, int n, double* t, int k, double fl, double res, double fwd) {
  qsort(t, k, sizeof(double), cmp);
  printf("%s %d %.5f %.5f %.1f %.2e %.2e\n", nm, n, t[0], t[k / 2], fl > 0 ? fl / t[0] * 1e-9 : 0.0, res, fwd); fflush(stdout);
}
static void acc(const double* A, const double* b, const double* x, const double* xt, int n, double* res, double* fwd) {
  double* r = malloc(n * 8); memcpy(r, b, n * 8);
  cblas_dgemv(CblasColMajor, CblasNoTrans, n, n, -1.0, A, n, x, 1, 1.0, r, 1);
  double nA = cblas_dnrm2(n * n, A, 1), nr = cblas_dnrm2(n, r, 1), nx = cblas_dnrm2(n, x, 1);
  for (int i = 0; i < n; i++) r[i] = x[i] - xt[i];
  *res = nr / (nA * nx); *fwd = cblas_dnrm2(n, r, 1) / cblas_dnrm2(n, xt, 1); free(r);
}

int main(int argc, char** argv) {
  int rounds = argc > 1 ? atoi(argv[1]) : 5, eig_max = argc > 2 ? atoi(argv[2]) : 4096;
  const char* what = argc > 3 ? argv[3] : "all";
  int sizes[] = {1024, 2048, 4096, 8192};
  printf("# NVPL BLAS %d LAPACK %d, %d OpenMP threads, rounds %d\n", nvpl_blas_get_version(), nvpl_lapack_get_version(), omp_get_max_threads(), rounds);
  printf("routine n min_s med_s GFLOPS_best relres fwderr\n");
  for (int si = 0; si < 4; si++) {
    int n = sizes[si]; size_t nn = (size_t)n * n; double n3 = (double)n * n * n; double t[3][16], w0;
    double *X = malloc(nn * 8), *Y = malloc(nn * 8), *C = malloc(nn * 8);
    float *Xf = malloc(nn * 4), *Yf = malloc(nn * 4), *Cf = malloc(nn * 4);
    for (size_t i = 0; i < nn; i++) { X[i] = urand(i, 1); Y[i] = urand(i, 2); Xf[i] = X[i]; Yf[i] = Y[i]; }
    if (!strcmp(what, "all") || !strcmp(what, "gemm")) {
      cblas_dgemm(CblasColMajor, CblasTrans, CblasNoTrans, n, n, n, 1, X, n, Y, n, 0, C, n);   /* warm-up */
      cblas_sgemm(CblasColMajor, CblasTrans, CblasNoTrans, n, n, n, 1, Xf, n, Yf, n, 0, Cf, n);
      for (int r = 0; r < rounds; r++) {
        w0 = omp_get_wtime(); cblas_dgemm(CblasColMajor, CblasTrans, CblasNoTrans, n, n, n, 1, X, n, Y, n, 0, C, n); t[0][r] = omp_get_wtime() - w0;
        w0 = omp_get_wtime(); cblas_sgemm(CblasColMajor, CblasTrans, CblasNoTrans, n, n, n, 1, Xf, n, Yf, n, 0, Cf, n); t[1][r] = omp_get_wtime() - w0;
      }
      double e = 0, q = 0; for (size_t i = 0; i < nn; i++) { e += (Cf[i] - C[i]) * (Cf[i] - C[i]); q += C[i] * C[i]; }
      report("dgemm", n, t[0], rounds, 2 * n3, 0, 0); report("sgemm", n, t[1], rounds, 2 * n3, sqrt(e / q), 0);
    }
    free(Y); free(Yf); free(Cf);
    if (!strcmp(what, "all") || !strcmp(what, "solve")) {
      double *A0 = malloc(nn * 8), *S0 = malloc(nn * 8), *A = C, *xt = malloc(n * 8), *b = malloc(n * 8), *bS = malloc(n * 8), *x = malloc(n * 8);
      float *Af = Xf, *xf = malloc(n * 4), *tauf = malloc(n * 4); double* tau = malloc(n * 8);
      for (size_t i = 0; i < nn; i++) { A0[i] = urand(i, 11); X[i] = urand(i, 12); }
      for (size_t i = 0; i < nn; i++) { int r = i % n, c = i / n; S0[i] = 0.5 * (X[i] + X[(size_t)r * n + c]) + (r == c ? n : 0); }
      for (int i = 0; i < n; i++) xt[i] = urand(i, 13);
      cblas_dgemv(CblasColMajor, CblasNoTrans, n, n, 1, A0, n, xt, 1, 0, b, 1);
      cblas_dgemv(CblasColMajor, CblasNoTrans, n, n, 1, S0, n, xt, 1, 0, bS, 1);
      int* ipiv = malloc(n * 4); int info, one = 1; char L = 'L', N = 'N';
      double tl[6][16], r6[6], f6[6];
      for (int r = 0; r < rounds; r++) {
        memcpy(A, A0, nn * 8); w0 = omp_get_wtime(); dgetrf_(&n, &n, A, &n, ipiv, &info); tl[0][r] = omp_get_wtime() - w0;
        if (r == 0) { memcpy(x, b, n * 8); dgetrs_(&N, &n, &one, A, &n, ipiv, x, &n, &info); acc(A0, b, x, xt, n, &r6[0], &f6[0]); }
        for (size_t i = 0; i < nn; i++) Af[i] = A0[i];
        w0 = omp_get_wtime(); sgetrf_(&n, &n, Af, &n, ipiv, &info); tl[1][r] = omp_get_wtime() - w0;
        if (r == 0) { for (int i = 0; i < n; i++) xf[i] = b[i]; sgetrs_(&N, &n, &one, Af, &n, ipiv, xf, &n, &info);
                      for (int i = 0; i < n; i++) x[i] = xf[i]; acc(A0, b, x, xt, n, &r6[1], &f6[1]); }
        memcpy(A, S0, nn * 8); w0 = omp_get_wtime(); dpotrf_(&L, &n, A, &n, &info); tl[2][r] = omp_get_wtime() - w0;
        if (r == 0) { memcpy(x, bS, n * 8); dpotrs_(&L, &n, &one, A, &n, x, &n, &info); acc(S0, bS, x, xt, n, &r6[2], &f6[2]); }
        for (size_t i = 0; i < nn; i++) Af[i] = S0[i];
        w0 = omp_get_wtime(); spotrf_(&L, &n, Af, &n, &info); tl[3][r] = omp_get_wtime() - w0;
        if (r == 0) { for (int i = 0; i < n; i++) xf[i] = bS[i]; spotrs_(&L, &n, &one, Af, &n, xf, &n, &info);
                      for (int i = 0; i < n; i++) x[i] = xf[i]; acc(S0, bS, x, xt, n, &r6[3], &f6[3]); }
        { int lw = -1; double q; dgeqrf_(&n, &n, A, &n, tau, &q, &lw, &info); lw = (int)q; double* wk = malloc((size_t)lw * 8);
          memcpy(A, A0, nn * 8); w0 = omp_get_wtime(); dgeqrf_(&n, &n, A, &n, tau, wk, &lw, &info); tl[4][r] = omp_get_wtime() - w0; free(wk); }
        { int lw = -1; float q; sgeqrf_(&n, &n, Af, &n, tauf, &q, &lw, &info); lw = (int)q; float* wk = malloc((size_t)lw * 4);
          for (size_t i = 0; i < nn; i++) Af[i] = A0[i]; w0 = omp_get_wtime(); sgeqrf_(&n, &n, Af, &n, tauf, wk, &lw, &info); tl[5][r] = omp_get_wtime() - w0; free(wk); }
      }
      report("getrf_FP64", n, tl[0], rounds, 2 * n3 / 3, r6[0], f6[0]); report("getrf_FP32", n, tl[1], rounds, 2 * n3 / 3, r6[1], f6[1]);
      report("potrf_FP64", n, tl[2], rounds, n3 / 3, r6[2], f6[2]); report("potrf_FP32", n, tl[3], rounds, n3 / 3, r6[3], f6[3]);
      report("geqrf_FP64", n, tl[4], rounds, 4 * n3 / 3, -1, -1); report("geqrf_FP32", n, tl[5], rounds, 4 * n3 / 3, -1, -1);
      if (n <= eig_max) {
        double te[2][4], *Wv = malloc(n * 8), *U = malloc(nn * 8), *VT = malloc(nn * 8); char V = 'V', S = 'S';
        for (int r = 0; r < 3; r++) {
          int lw = -1, liw = -1, iq; double q; dsyevd_(&V, &L, &n, A, &n, Wv, &q, &lw, &iq, &liw, &info);
          lw = (int)q; liw = iq; double* wk = malloc((size_t)lw * 8); int* iw = malloc((size_t)liw * 4);
          memcpy(A, S0, nn * 8); w0 = omp_get_wtime(); dsyevd_(&V, &L, &n, A, &n, Wv, wk, &lw, iw, &liw, &info); te[0][r] = omp_get_wtime() - w0;
          free(wk); free(iw);
          lw = -1; dgesvd_(&S, &S, &n, &n, A, &n, Wv, U, &n, VT, &n, &q, &lw, &info); lw = (int)q; wk = malloc((size_t)lw * 8);
          memcpy(A, A0, nn * 8); w0 = omp_get_wtime(); dgesvd_(&S, &S, &n, &n, A, &n, Wv, U, &n, VT, &n, wk, &lw, &info); te[1][r] = omp_get_wtime() - w0;
          free(wk);
        }
        report("syevd_FP64", n, te[0], 3, 0, -1, -1); report("gesvd_FP64", n, te[1], 3, 0, -1, -1);
        free(Wv); free(U); free(VT);
      }
      free(A0); free(S0); free(xt); free(b); free(bS); free(x); free(xf); free(tauf); free(tau); free(ipiv);
    }
    free(X); free(Xf); free(C);
  }
  return 0;
}
