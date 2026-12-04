// spmv_gpu.cu: cuSPARSE generic API on the GB10: SpMV in three storage formats (CSR, COO,
// sliced ELL), SpMM with 16 right-hand sides, and SpGEMM C = A*A.
// usage: spmv_gpu <poisson|rand> <g or n> <rounds>
//   poisson g : the 7-point Laplacian of poisson.h on g^3 points
//   rand n    : n rows, row lengths uniform in [1, 27], random columns (irregular rows)
#include "poisson.h"
#include <cstring>
#include <string>
#include <random>
#include <cuda_runtime.h>
#include <cusparse.h>
#define CK(x) do { int e_ = (int)(x); if (e_) { printf("ERROR %s -> %d (line %d)\n", #x, e_, __LINE__); exit(1); } } while (0)

static Csr randmat(int n) {
  Csr A; A.n = n; A.rp.resize(n + 1); std::mt19937 rng(1);
  std::uniform_int_distribution<int> len(1, 27), col(0, n - 1);
  for (int r = 0; r < n; r++) {
    A.rp[r] = (int)A.ci.size(); int L = len(rng); std::vector<int> c(L);
    for (int &v : c) v = col(rng);
    std::sort(c.begin(), c.end()); c.erase(std::unique(c.begin(), c.end()), c.end());
    for (int v : c) { A.ci.push_back(v); A.v.push_back(1.0 / (1 + (v % 7))); }
  }
  A.rp[n] = (int)A.ci.size(); return A;
}

template <class F> static void timeit(const char *what, int rounds, int reps, double bytes, double flops, F f) {
  std::vector<double> t; cudaEvent_t e0, e1; cudaEventCreate(&e0); cudaEventCreate(&e1);
  f(); cudaDeviceSynchronize();                                  // warm-up
  for (int r = 0; r < rounds; r++) {
    cudaEventRecord(e0); for (int i = 0; i < reps; i++) f(); cudaEventRecord(e1); cudaEventSynchronize(e1);
    float ms; cudaEventElapsedTime(&ms, e0, e1); t.push_back(ms / 1e3 / reps);
  }
  printf("%-10s min %.3e s med %.3e s  GFLOPs %.2f  GBs %.1f\n", what, vmin(t), vmed(t), flops / vmin(t) / 1e9,
         bytes / vmin(t) / 1e9);
}

int main(int argc, char **argv) {
  std::string kind = argv[1]; int sz = atoi(argv[2]), rounds = atoi(argv[3]);
  Csr A = kind == "poisson" ? poisson3d(sz) : randmat(sz);
  int n = A.n; long nnz = A.nnz();
  printf("matrix %s %d n=%d nnz=%ld\n", kind.c_str(), sz, n, nnz);
  // COO row indices and sliced ELL (slice 32, padding column -1) built on the host
  std::vector<int> cooRow(nnz);
  for (int r = 0; r < n; r++) for (int p = A.rp[r]; p < A.rp[r + 1]; p++) cooRow[p] = r;
  const int S = 32; int ns = (n + S - 1) / S; std::vector<int> so(ns + 1, 0);
  for (int s = 0; s < ns; s++) {
    int w = 0; for (int r = s * S; r < std::min(n, (s + 1) * S); r++) w = std::max(w, A.rp[r + 1] - A.rp[r]);
    so[s + 1] = so[s] + w * S;
  }
  long sellSize = so[ns]; std::vector<int> sc(sellSize, -1); std::vector<double> sv(sellSize, 0.0);
  for (int r = 0; r < n; r++) {
    int s = r / S, lane = r % S;
    for (int j = 0; j < A.rp[r + 1] - A.rp[r]; j++) {
      long o = so[s] + (long)j * S + lane; sc[o] = A.ci[A.rp[r] + j]; sv[o] = A.v[A.rp[r] + j];
    }
  }
  printf("sliced ELL slice %d stored %ld (padding %.1f%%)\n", S, sellSize, 100.0 * (sellSize - nnz) / sellSize);
  auto up = [](const void *h, size_t bytes) { void *d; CK(cudaMalloc(&d, bytes)); cudaMemcpy(d, h, bytes, cudaMemcpyHostToDevice); return d; };
  int *drp = (int *)up(A.rp.data(), (n + 1) * 4), *dci = (int *)up(A.ci.data(), nnz * 4), *dcr = (int *)up(cooRow.data(), nnz * 4);
  double *dv = (double *)up(A.v.data(), nnz * 8);
  int *dso = (int *)up(so.data(), (ns + 1) * 4), *dsc = (int *)up(sc.data(), sellSize * 4);
  double *dsv = (double *)up(sv.data(), sellSize * 8);
  const int K = 16; std::vector<double> hx((size_t)n * K, 1.0);
  double *dx = (double *)up(hx.data(), (size_t)n * K * 8), *dy; CK(cudaMalloc(&dy, (size_t)n * K * 8));

  cusparseHandle_t h; CK(cusparseCreate(&h));
  cusparseSpMatDescr_t mCsr, mCoo, mSell; cusparseDnVecDescr_t vx, vy;
  CK(cusparseCreateCsr(&mCsr, n, n, nnz, drp, dci, dv, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F));
  CK(cusparseCreateCoo(&mCoo, n, n, nnz, dcr, dci, dv, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F));
  CK(cusparseCreateSlicedEll(&mSell, n, n, nnz, sellSize, S, dso, dsc, dsv, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_32I,
                             CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F));
  CK(cusparseCreateDnVec(&vx, n, dx, CUDA_R_64F)); CK(cusparseCreateDnVec(&vy, n, dy, CUDA_R_64F));
  double one = 1, zero = 0; auto op = CUSPARSE_OPERATION_NON_TRANSPOSE;
  double flops = 2.0 * nnz, vecb = 2.0 * n * 8;
  struct { const char *name; cusparseSpMatDescr_t m; cusparseSpMVAlg_t alg; double bytes; } cases[] = {
      {"csr", mCsr, CUSPARSE_SPMV_CSR_ALG1, nnz * 12.0 + (n + 1) * 4.0 + vecb},
      {"csr_alg2", mCsr, CUSPARSE_SPMV_CSR_ALG2, nnz * 12.0 + (n + 1) * 4.0 + vecb},
      {"coo", mCoo, CUSPARSE_SPMV_COO_ALG1, nnz * 16.0 + vecb},
      {"sell", mSell, CUSPARSE_SPMV_SELL_ALG1, sellSize * 12.0 + (ns + 1) * 4.0 + vecb}};
  std::vector<double> ref;
  for (auto &c : cases) {
    size_t bs; void *buf;
    CK(cusparseSpMV_bufferSize(h, op, &one, c.m, vx, &zero, vy, CUDA_R_64F, c.alg, &bs)); CK(cudaMalloc(&buf, bs + 8));
    timeit(c.name, rounds, 50, c.bytes, flops, [&] { cusparseSpMV(h, op, &one, c.m, vx, &zero, vy, CUDA_R_64F, c.alg, buf); });
    std::vector<double> y(n); cudaMemcpy(y.data(), dy, n * 8, cudaMemcpyDeviceToHost);
    if (ref.empty()) ref = y;
    double e = 0; for (int i = 0; i < n; i++) e = std::max(e, std::fabs(y[i] - ref[i]));
    printf("           max |y - y_csr| = %.2e\n", e); cudaFree(buf);
  }
  // SpMM: Y = A X with K = 16 columns (column major)
  cusparseDnMatDescr_t mX, mY;
  CK(cusparseCreateDnMat(&mX, n, K, n, dx, CUDA_R_64F, CUSPARSE_ORDER_COL));
  CK(cusparseCreateDnMat(&mY, n, K, n, dy, CUDA_R_64F, CUSPARSE_ORDER_COL));
  { size_t bs; void *buf;
    CK(cusparseSpMM_bufferSize(h, op, op, &one, mCsr, mX, &zero, mY, CUDA_R_64F, CUSPARSE_SPMM_CSR_ALG2, &bs)); CK(cudaMalloc(&buf, bs + 8));
    timeit("spmm16", rounds, 10, nnz * 12.0 + 2.0 * n * K * 8, flops * K,
           [&] { cusparseSpMM(h, op, op, &one, mCsr, mX, &zero, mY, CUDA_R_64F, CUSPARSE_SPMM_CSR_ALG2, buf); });
    cudaFree(buf); }
  // SpGEMM: C = A * A (work estimation, compute, copy), timed as a whole with fresh descriptors
  std::vector<double> tg; long cnnz = 0;
  for (int r = 0; r < rounds + 1; r++) {
    cudaDeviceSynchronize(); double t0 = now_s();
    cusparseSpMatDescr_t mC; CK(cusparseCreateCsr(&mC, n, n, 0, nullptr, nullptr, nullptr, CUSPARSE_INDEX_32I, CUSPARSE_INDEX_32I,
                                                  CUSPARSE_INDEX_BASE_ZERO, CUDA_R_64F));
    cusparseSpGEMMDescr_t gd; CK(cusparseSpGEMM_createDescr(&gd));
    size_t b1 = 0, b2 = 0; void *d1 = nullptr, *d2 = nullptr; auto ga = CUSPARSE_SPGEMM_DEFAULT;
    CK(cusparseSpGEMM_workEstimation(h, op, op, &one, mCsr, mCsr, &zero, mC, CUDA_R_64F, ga, gd, &b1, nullptr));
    CK(cudaMalloc(&d1, b1 + 8));
    CK(cusparseSpGEMM_workEstimation(h, op, op, &one, mCsr, mCsr, &zero, mC, CUDA_R_64F, ga, gd, &b1, d1));
    CK(cusparseSpGEMM_compute(h, op, op, &one, mCsr, mCsr, &zero, mC, CUDA_R_64F, ga, gd, &b2, nullptr));
    CK(cudaMalloc(&d2, b2 + 8));
    CK(cusparseSpGEMM_compute(h, op, op, &one, mCsr, mCsr, &zero, mC, CUDA_R_64F, ga, gd, &b2, d2));
    int64_t cr, cc, cn; CK(cusparseSpMatGetSize(mC, &cr, &cc, &cn));
    int *crp, *cci; double *cv; CK(cudaMalloc(&crp, (n + 1) * 4)); CK(cudaMalloc(&cci, cn * 4)); CK(cudaMalloc(&cv, cn * 8));
    CK(cusparseCsrSetPointers(mC, crp, cci, cv));
    CK(cusparseSpGEMM_copy(h, op, op, &one, mCsr, mCsr, &zero, mC, CUDA_R_64F, ga, gd));
    cudaDeviceSynchronize(); double t1 = now_s(); if (r) tg.push_back(t1 - t0); cnnz = cn;
    if (r == rounds) printf("spgemm buffers %.1f MB + %.1f MB\n", b1 / 1e6, b2 / 1e6);
    cusparseSpGEMM_destroyDescr(gd); cusparseDestroySpMat(mC); cudaFree(d1); cudaFree(d2); cudaFree(crp); cudaFree(cci); cudaFree(cv);
  }
  printf("spgemm     min %.3e s med %.3e s  nnz(A*A) %ld\n", vmin(tg), vmed(tg), cnnz);
  return 0;
}
