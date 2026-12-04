/* NVPL (Arm CPU math for Grace/GB10 host cores): BLAS dgemm, LAPACK dpotrf, FFT (FFTW API), RAND */
#include <stdio.h>
#include <math.h>
#include <complex.h>
#include <nvpl_blas.h>
#include <nvpl_blas_cblas.h>
#include <nvpl_lapack.h>
#include <nvpl_fftw.h>
#include <nvpl_rand.h>
int main(void) {
  enum { N = 32 }; static double A[N*N], B[N*N], C[N*N];
  for (int i = 0; i < N*N; i++) { A[i] = (i % N == i / N); B[i] = i; }
  cblas_dgemm(CblasColMajor, CblasNoTrans, CblasNoTrans, N, N, N, 1.0, A, N, B, N, 0.0, C, N);
  printf("NVPL-BLAS %s v%d dgemm I*B C[777]=%g\n", C[777] == 777 ? "PASS" : "FAIL", nvpl_blas_get_version(), C[777]);
  for (int i = 0; i < N*N; i++) A[i] = (i % N == i / N) ? 4.0 : 0.0; nvpl_int_t info; char lo = 'L'; nvpl_int_t n = N;
  dpotrf_(&lo, &n, A, &n, &info);
  printf("NVPL-LAPACK %s v%d dpotrf diag(4) L55=%g\n", info == 0 && A[5*N+5] == 2 ? "PASS" : "FAIL", nvpl_lapack_get_version(), A[5*N+5]);
  enum { M = 1024 }; static fftw_complex x[M]; for (int i = 0; i < M; i++) x[i] = (i == 0);
  fftw_plan p = fftw_plan_dft_1d(M, x, x, FFTW_FORWARD, FFTW_ESTIMATE); fftw_execute(p); fftw_destroy_plan(p);
  printf("NVPL-FFT %s v%d 1024-pt FFT of delta X[333]=%g\n", fabs(creal(x[333]) - 1) < 1e-12 ? "PASS" : "FAIL", nvpl_fft_get_version(), creal(x[333]));
  nvplRandGenerator_t g; float u[M]; nvplRandCreateGenerator(&g, NVPL_RAND_RNG_PSEUDO_PHILOX4_32_10); nvplRandSetPseudoRandomGeneratorSeed(g, 1);
  nvplRandGenerateUniform(g, u, M); double s = 0; for (int i = 0; i < M; i++) s += u[i]; nvplRandDestroyGenerator(g);
  int rv; nvplRandGetVersion(&rv); printf("NVPL-RAND %s v%d mean=%.4f\n", fabs(s/M - 0.5) < 0.05 ? "PASS" : "FAIL", rv, s/M);
  return 0;
}
