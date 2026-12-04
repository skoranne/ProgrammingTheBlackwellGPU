// poisson_cpu.cpp: the CPU baseline for the CG of poisson_gpu.cu on the Arm cores of the GB10:
// NVPL Sparse SpMV (generic API, CSR) + OpenMP level-1 loops; also an SpMV-only timing.
// usage: poisson_cpu <g> <rounds> <threads>     (OMP_PROC_BIND / OMP_PLACES as set by the caller)
#include "poisson.h"
#include <cstdlib>
#include <omp.h>
#include <nvpl_sparse.h>
#define CK(x) do { int e_ = (int)(x); if (e_) { printf("ERROR %s -> %d\n", #x, e_); exit(1); } } while (0)

static double dot(const double *a, const double *c, int n) {
  double s = 0;
#pragma omp parallel for reduction(+ : s) schedule(static)
  for (int i = 0; i < n; i++) s += a[i] * c[i];
  return s;
}

int main(int argc, char **argv) {
  int g = atoi(argv[1]), rounds = atoi(argv[2]), nt = atoi(argv[3]);
  omp_set_num_threads(nt); nvpl_sparse_set_num_threads(nt);
  Csr A = poisson3d(g); std::vector<double> xt, b; make_rhs(A, xt, b);
  int n = A.n; long nnz = A.nnz();
  std::vector<double> x(n), r(n), p(n), q(n);
  nvpl_sparse_handle_t h; CK(nvpl_sparse_create(&h));
  nvpl_sparse_sp_mat_descr_t mA; nvpl_sparse_dn_vec_descr_t vP, vQ;
  CK(nvpl_sparse_create_csr(&mA, n, n, nnz, A.rp.data(), A.ci.data(), A.v.data(), NVPL_SPARSE_INDEX_32I,
                            NVPL_SPARSE_INDEX_32I, NVPL_SPARSE_INDEX_BASE_ZERO, NVPL_SPARSE_R_64F));
  CK(nvpl_sparse_create_dn_vec(&vP, n, p.data(), NVPL_SPARSE_R_64F));
  CK(nvpl_sparse_create_dn_vec(&vQ, n, q.data(), NVPL_SPARSE_R_64F));
  nvpl_sparse_spmv_descr_t sd; CK(nvpl_sparse_spmv_create_descr(&sd));
  double one = 1, zero = 0; size_t bs;
  auto op = NVPL_SPARSE_OPERATION_NON_TRANSPOSE; auto alg = NVPL_SPARSE_SPMV_ALG_DEFAULT;
  CK(nvpl_sparse_spmv_buffer_size(h, op, &one, mA, vP, &zero, vQ, vQ, NVPL_SPARSE_R_64F, alg, sd, &bs));
  std::vector<char> buf(bs + 8);
  CK(nvpl_sparse_spmv_analysis(h, op, &one, mA, vP, &zero, vQ, vQ, NVPL_SPARSE_R_64F, alg, sd, buf.data()));
  // SpMV alone (100 products) for the SpMV comparison
  for (int i = 0; i < n; i++) p[i] = 1.0;
  std::vector<double> tsp;
  for (int rr = 0; rr < rounds; rr++) {
    double t0 = now_s();
    for (int it = 0; it < 100; it++)
      CK(nvpl_sparse_spmv(h, op, &one, mA, vP, &zero, vQ, vQ, NVPL_SPARSE_R_64F, alg, sd));
    tsp.push_back((now_s() - t0) / 100);
  }
  printf("SPMV cpu threads %d n %d nnz %ld min %.3e s med %.3e s GFLOPs %.2f GBs %.1f\n", nt, n, nnz, vmin(tsp), vmed(tsp),
         2.0 * nnz / vmin(tsp) / 1e9, (nnz * 12.0 + n * 4.0 + 2 * n * 8.0) / vmin(tsp) / 1e9);
  // the same product with a plain OpenMP CSR loop, for reference
  std::vector<double> tom;
  for (int rr = 0; rr < rounds; rr++) {
    double t0 = now_s();
    for (int it = 0; it < 100; it++) {
#pragma omp parallel for schedule(static)
      for (int i = 0; i < n; i++) { double s = 0; for (int p2 = A.rp[i]; p2 < A.rp[i + 1]; p2++) s += A.v[p2] * p[A.ci[p2]]; q[i] = s; }
    }
    tom.push_back((now_s() - t0) / 100);
  }
  printf("SPMV omp_loop threads %d min %.3e s med %.3e s GFLOPs %.2f\n", nt, vmin(tom), vmed(tom), 2.0 * nnz / vmin(tom) / 1e9);
  const double tol = 1e-8; const int maxit = 20000; std::vector<double> tt; int k = 0; double relres = 0, relerr = 0;
  for (int rr = 0; rr < rounds; rr++) {
    double t0 = now_s();
#pragma omp parallel for schedule(static)
    for (int i = 0; i < n; i++) { x[i] = 0; r[i] = b[i]; p[i] = b[i]; }
    double rho = dot(r.data(), r.data(), n), bn = rho; k = 0;
    while (k < maxit && rho > tol * tol * bn) {
      CK(nvpl_sparse_spmv(h, op, &one, mA, vP, &zero, vQ, vQ, NVPL_SPARSE_R_64F, alg, sd));
      double alpha = rho / dot(p.data(), q.data(), n);
#pragma omp parallel for schedule(static)
      for (int i = 0; i < n; i++) { x[i] += alpha * p[i]; r[i] -= alpha * q[i]; }
      double rho1 = dot(r.data(), r.data(), n), beta = rho1 / rho; rho = rho1;
#pragma omp parallel for schedule(static)
      for (int i = 0; i < n; i++) p[i] = r[i] + beta * p[i];
      k++;
    }
    tt.push_back(now_s() - t0);
    check(A, x, b, xt, relres, relerr);
    printf("round %d cg %.4f s iters %d relres %.2e relerr %.2e\n", rr, tt.back(), k, relres, relerr);
  }
  printf("SUMMARY solver=nvpl_cg threads=%d g=%d n=%d nnz=%ld total_min %.4f total_med %.4f iters %d relres %.2e relerr %.2e\n",
         nt, g, n, nnz, vmin(tt), vmed(tt), k, relres, relerr);
  return 0;
}
