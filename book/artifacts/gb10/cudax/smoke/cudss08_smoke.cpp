// cuDSS 0.8 (tarball in ~/opt/cudss-0.8; 0.8 API: cudssDataType_t, separate offset/index types in CreateCsr): solve a 1024x1024 SPD tridiagonal system, check residual
#include <cstdio>
#include <vector>
#include <cmath>
#include <cuda_runtime.h>
#include <cudss.h>
int main() {
  const int n = 1024; std::vector<int> rp(n+1), ci; std::vector<double> v, b(n, 1.0), x(n);
  for (int i = 0; i < n; i++) { rp[i] = ci.size(); if (i) { ci.push_back(i-1); v.push_back(-1); } ci.push_back(i); v.push_back(4); if (i < n-1) { ci.push_back(i+1); v.push_back(-1); } } rp[n] = ci.size();
  int nnz = ci.size(); int *drp, *dci; double *dv, *db, *dx;
  cudaMalloc(&drp, (n+1)*4); cudaMalloc(&dci, nnz*4); cudaMalloc(&dv, nnz*8); cudaMalloc(&db, n*8); cudaMalloc(&dx, n*8);
  cudaMemcpy(drp, rp.data(), (n+1)*4, cudaMemcpyHostToDevice); cudaMemcpy(dci, ci.data(), nnz*4, cudaMemcpyHostToDevice); cudaMemcpy(dv, v.data(), nnz*8, cudaMemcpyHostToDevice); cudaMemcpy(db, b.data(), n*8, cudaMemcpyHostToDevice);
  cudssHandle_t h; cudssCreate(&h); cudssConfig_t cf; cudssConfigCreate(&cf); cudssData_t d; cudssDataCreate(h, &d);
  cudssMatrix_t A, X, B; cudssMatrixCreateCsr(&A, n, n, nnz, drp, nullptr, dci, dv, CUDSS_R_32I, CUDSS_R_32I, CUDSS_R_64F, CUDSS_MTYPE_SPD, CUDSS_MVIEW_FULL, CUDSS_BASE_ZERO);
  cudssMatrixCreateDn(&B, n, 1, n, db, CUDSS_R_64F, CUDSS_LAYOUT_COL_MAJOR); cudssMatrixCreateDn(&X, n, 1, n, dx, CUDSS_R_64F, CUDSS_LAYOUT_COL_MAJOR);
  int st = cudssExecute(h, CUDSS_PHASE_ANALYSIS, cf, d, A, X, B) | cudssExecute(h, CUDSS_PHASE_FACTORIZATION, cf, d, A, X, B) | cudssExecute(h, CUDSS_PHASE_SOLVE, cf, d, A, X, B);
  cudaDeviceSynchronize(); cudaMemcpy(x.data(), dx, n*8, cudaMemcpyDeviceToHost);
  double r = 0; for (int i = 0; i < n; i++) { double s = 4*x[i] - (i ? x[i-1] : 0) - (i < n-1 ? x[i+1] : 0); r = fmax(r, fabs(s - 1)); }
  int ma, mi, pa; cudssGetProperty(MAJOR_VERSION, &ma); cudssGetProperty(MINOR_VERSION, &mi); cudssGetProperty(PATCH_LEVEL, &pa);
  printf("cuDSS(C) %s v%d.%d.%d tridiag n=%d max residual %.2e\n", st == 0 && r < 1e-12 ? "PASS" : "FAIL", ma, mi, pa, n, r); return 0;
}
