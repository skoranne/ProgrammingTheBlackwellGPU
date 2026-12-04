// cusolver_bench.cu: dense factorizations with cuSOLVER (64-bit X API) in FP64 and FP32, the mixed-precision
// iterative-refinement solvers (DDgesv, DSgesv, DHgesv, DBgesv), and the accuracy of every solve.
// Build: nvcc -O3 -arch=sm_121 -std=c++17 cusolver_bench.cu -lcusolver -lcublas -o cusolver_bench
#include "dense_common.h"
#include <cmath>
#include <cstring>
#include <string>
#include <functional>
#include <cusolverDn.h>
#include <cublas_v2.h>

static cusolverDnHandle_t sh; static cusolverDnParams_t prm; static cublasHandle_t bh;
static int* dinfo;

__global__ void d2s(const double* x, float* y, size_t n) { size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; if (i < n) y[i] = (float)x[i]; }
__global__ void s2d(const float* x, double* y, size_t n) { size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; if (i < n) y[i] = x[i]; }
// general test matrix: uniform [-1,1); SPD test matrix: (X + X^T)/2 + n I (diagonally dominant)
__global__ void make_spd(const double* x, double* a, int n) {
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; if (i >= (size_t)n * n) return;
  int r = i % n, c = i / n; a[i] = 0.5 * (x[i] + x[(size_t)r * n + c]) + (r == c ? n : 0);
}
// relative residual ||b - A x||_2 / (||A||_F ||x||_2) in FP64, and forward error against x_true
static void accuracy(const double* A, double nA, const double* b, const double* x, const double* xt, int n, double* res, double* fwd) {
  double *r; CK(cudaMalloc(&r, n * 8)); CK(cudaMemcpy(r, b, n * 8, cudaMemcpyDeviceToDevice));
  double m1 = -1, one = 1; CB(cublasDgemv(bh, CUBLAS_OP_N, n, n, &m1, A, n, x, 1, &one, r, 1));
  double nr, nx; CB(cublasDnrm2(bh, n, r, 1, &nr)); CB(cublasDnrm2(bh, n, x, 1, &nx));
  CK(cudaMemcpy(r, x, n * 8, cudaMemcpyDeviceToDevice)); CB(cublasDaxpy(bh, n, &m1, xt, 1, r, 1));
  double ne, nt; CB(cublasDnrm2(bh, n, r, 1, &ne)); CB(cublasDnrm2(bh, n, xt, 1, &nt));
  *res = nr / (nA * nx); *fwd = ne / nt; cudaFree(r);
}

struct Result { std::string name; int n; std::vector<double> t; double res = -1, fwd = -1, flops = 0; int iter = 0; };

// time `body` with events after `setup` (setup restores the input and is not timed)
static double timed(std::function<void()> setup, std::function<void()> body) {
  setup(); CK(cudaDeviceSynchronize());
  cudaEvent_t a, b; CK(cudaEventCreate(&a)); CK(cudaEventCreate(&b));
  CK(cudaEventRecord(a)); body(); CK(cudaEventRecord(b)); CK(cudaEventSynchronize(b));
  float ms; CK(cudaEventElapsedTime(&ms, a, b)); cudaEventDestroy(a); cudaEventDestroy(b); return ms * 1e-3;
}

int main(int argc, char** argv) {
  int rounds = argc > 1 ? atoi(argv[1]) : 5;
  std::vector<int> sizes = {1024, 2048, 4096, 8192};
  int eig_max = argc > 2 ? atoi(argv[2]) : 4096;
  CB(cusolverDnCreate(&sh)); CB(cusolverDnCreateParams(&prm)); CB(cublasCreate(&bh)); CK(cudaMalloc(&dinfo, 4));
  int ver; cusolverGetVersion(&ver);
  printf("# cuSOLVER %d, rounds %d (eig/svd rounds 3, n <= %d)\n", ver, rounds, eig_max);
  printf("routine n min_s med_s GFLOPS_best relres fwderr irs_iter\n");
  for (int n : sizes) {
    size_t nn = (size_t)n * n; unsigned g = (unsigned)((nn + 255) / 256);
    double *A0, *S0, *A, *b, *xt, *x; float *Af, *bf;
    CK(cudaMalloc(&A0, nn * 8)); CK(cudaMalloc(&S0, nn * 8)); CK(cudaMalloc(&A, nn * 8)); CK(cudaMalloc(&Af, nn * 4));
    CK(cudaMalloc(&b, n * 8)); CK(cudaMalloc(&xt, n * 8)); CK(cudaMalloc(&x, n * 8)); CK(cudaMalloc(&bf, n * 4));
    fill_dev(A0, nn, 11); fill_dev(A, nn, 12); make_spd<<<g, 256>>>(A, S0, n); fill_dev(xt, n, 13);
    double nA, nS; CB(cublasDnrm2(bh, (int)nn, A0, 1, &nA)); CB(cublasDnrm2(bh, (int)nn, S0, 1, &nS));
    double *bS; CK(cudaMalloc(&bS, n * 8));
    { double one = 1, zero = 0; CB(cublasDgemv(bh, CUBLAS_OP_N, n, n, &one, A0, n, xt, 1, &zero, b, 1));
      CB(cublasDgemv(bh, CUBLAS_OP_N, n, n, &one, S0, n, xt, 1, &zero, bS, 1)); }
    int64_t* ipiv; CK(cudaMalloc(&ipiv, n * 8)); int* ipiv32; CK(cudaMalloc(&ipiv32, n * 4));
    // workspaces (sized for the largest user)
    size_t wd = 0, wh = 0, d1, h1;
    for (cudaDataType ty : {CUDA_R_64F, CUDA_R_32F}) {
      CB(cusolverDnXgetrf_bufferSize(sh, prm, n, n, ty, A, n, ty, &d1, &h1)); wd = std::max(wd, d1); wh = std::max(wh, h1);
      CB(cusolverDnXpotrf_bufferSize(sh, prm, CUBLAS_FILL_MODE_LOWER, n, ty, A, n, ty, &d1, &h1)); wd = std::max(wd, d1); wh = std::max(wh, h1);
      CB(cusolverDnXgeqrf_bufferSize(sh, prm, n, n, ty, A, n, ty, x, ty, &d1, &h1)); wd = std::max(wd, d1); wh = std::max(wh, h1);
    }
    double *W = nullptr, *U = nullptr, *VT = nullptr;
    bool eig = n <= eig_max;
    if (eig) {
      CK(cudaMalloc(&W, n * 8)); CK(cudaMalloc(&U, nn * 8)); CK(cudaMalloc(&VT, nn * 8));
      CB(cusolverDnXsyevd_bufferSize(sh, prm, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER, n, CUDA_R_64F, A, n, CUDA_R_64F, W, CUDA_R_64F, &d1, &h1));
      wd = std::max(wd, d1); wh = std::max(wh, h1);
      CB(cusolverDnXgesvd_bufferSize(sh, prm, 'S', 'S', n, n, CUDA_R_64F, A, n, CUDA_R_64F, W, CUDA_R_64F, U, n, CUDA_R_64F, VT, n, CUDA_R_64F, &d1, &h1));
      wd = std::max(wd, d1); wh = std::max(wh, h1);
    }
    size_t irs = 0;
    for (int k = 0; k < 4; k++) { size_t l = 0;
      if (k == 0) CB(cusolverDnDDgesv_bufferSize(sh, n, 1, A, n, ipiv32, b, n, x, n, nullptr, &l));
      if (k == 1) CB(cusolverDnDSgesv_bufferSize(sh, n, 1, A, n, ipiv32, b, n, x, n, nullptr, &l));
      if (k == 2) CB(cusolverDnDHgesv_bufferSize(sh, n, 1, A, n, ipiv32, b, n, x, n, nullptr, &l));
      if (k == 3) CB(cusolverDnDBgesv_bufferSize(sh, n, 1, A, n, ipiv32, b, n, x, n, nullptr, &l));
      irs = std::max(irs, l); }
    wd = std::max(wd, irs);
    void *wdev, *whost = malloc(std::max<size_t>(wh, 8)); CK(cudaMalloc(&wdev, std::max<size_t>(wd, 8)));
    double n3 = (double)n * n * n;
    std::vector<Result> R;
    auto add = [&](std::string nm, double fl) { Result r; r.name = nm; r.n = n; r.flops = fl; R.push_back(r); return (int)R.size() - 1; };
    int iLUd = add("getrf_FP64", 2 * n3 / 3), iLUs = add("getrf_FP32", 2 * n3 / 3), iCHd = add("potrf_FP64", n3 / 3),
        iCHs = add("potrf_FP32", n3 / 3), iQRd = add("geqrf_FP64", 4 * n3 / 3), iQRs = add("geqrf_FP32", 4 * n3 / 3);
    int iIRS[4] = {add("DDgesv", 2 * n3 / 3), add("DSgesv", 2 * n3 / 3), add("DHgesv", 2 * n3 / 3), add("DBgesv", 2 * n3 / 3)};
    int iEV = eig ? add("syevd_FP64", 0) : -1, iSVD = eig ? add("gesvd_FP64", 0) : -1;
    auto cpA = [&] { CK(cudaMemcpy(A, A0, nn * 8, cudaMemcpyDeviceToDevice)); };
    auto cpS = [&] { CK(cudaMemcpy(A, S0, nn * 8, cudaMemcpyDeviceToDevice)); };
    auto cpAf = [&] { d2s<<<g, 256>>>(A0, Af, nn); };
    auto cpSf = [&] { d2s<<<g, 256>>>(S0, Af, nn); };
    auto getrf = [&](cudaDataType ty, void* M) { CB(cusolverDnXgetrf(sh, prm, n, n, ty, M, n, ipiv, ty, wdev, wd, whost, wh, dinfo)); };
    auto potrf = [&](cudaDataType ty, void* M) { CB(cusolverDnXpotrf(sh, prm, CUBLAS_FILL_MODE_LOWER, n, ty, M, n, ty, wdev, wd, whost, wh, dinfo)); };
    auto geqrf = [&](cudaDataType ty, void* M) { CB(cusolverDnXgeqrf(sh, prm, n, n, ty, M, n, ty, x, ty, wdev, wd, whost, wh, dinfo)); };
    int it = 0;
    auto irsrun = [&](int k) {
      if (k == 0) CB(cusolverDnDDgesv(sh, n, 1, A, n, ipiv32, b, n, x, n, wdev, irs, &it, dinfo));
      if (k == 1) CB(cusolverDnDSgesv(sh, n, 1, A, n, ipiv32, b, n, x, n, wdev, irs, &it, dinfo));
      if (k == 2) CB(cusolverDnDHgesv(sh, n, 1, A, n, ipiv32, b, n, x, n, wdev, irs, &it, dinfo));
      if (k == 3) CB(cusolverDnDBgesv(sh, n, 1, A, n, ipiv32, b, n, x, n, wdev, irs, &it, dinfo)); };
    for (int r = 0; r < rounds; r++) {
      R[iLUd].t.push_back(timed(cpA, [&] { getrf(CUDA_R_64F, A); }));
      R[iLUs].t.push_back(timed(cpAf, [&] { getrf(CUDA_R_32F, Af); }));
      R[iCHd].t.push_back(timed(cpS, [&] { potrf(CUDA_R_64F, A); }));
      R[iCHs].t.push_back(timed(cpSf, [&] { potrf(CUDA_R_32F, Af); }));
      R[iQRd].t.push_back(timed(cpA, [&] { geqrf(CUDA_R_64F, A); }));
      R[iQRs].t.push_back(timed(cpAf, [&] { geqrf(CUDA_R_32F, Af); }));
      for (int k = 0; k < 4; k++) { R[iIRS[k]].t.push_back(timed(cpA, [&] { irsrun(k); })); R[iIRS[k]].iter = it; }
      if (eig && r < 3) {
        R[iEV].t.push_back(timed(cpS, [&] { CB(cusolverDnXsyevd(sh, prm, CUSOLVER_EIG_MODE_VECTOR, CUBLAS_FILL_MODE_LOWER, n, CUDA_R_64F, A, n,
                                                               CUDA_R_64F, W, CUDA_R_64F, wdev, wd, whost, wh, dinfo)); }));
        R[iSVD].t.push_back(timed(cpA, [&] { CB(cusolverDnXgesvd(sh, prm, 'S', 'S', n, n, CUDA_R_64F, A, n, CUDA_R_64F, W, CUDA_R_64F, U, n,
                                                                CUDA_R_64F, VT, n, CUDA_R_64F, wdev, wd, whost, wh, dinfo)); }));
      }
    }
    // accuracy of the solves: factor again, then solve and measure in FP64
    cpA(); getrf(CUDA_R_64F, A); CK(cudaMemcpy(x, b, n * 8, cudaMemcpyDeviceToDevice));
    CB(cusolverDnXgetrs(sh, prm, CUBLAS_OP_N, n, 1, CUDA_R_64F, A, n, ipiv, CUDA_R_64F, x, n, dinfo));
    accuracy(A0, nA, b, x, xt, n, &R[iLUd].res, &R[iLUd].fwd);
    cpAf(); getrf(CUDA_R_32F, Af); d2s<<<(n + 255) / 256, 256>>>(b, bf, n);
    CB(cusolverDnXgetrs(sh, prm, CUBLAS_OP_N, n, 1, CUDA_R_32F, Af, n, ipiv, CUDA_R_32F, bf, n, dinfo));
    s2d<<<(n + 255) / 256, 256>>>(bf, x, n); accuracy(A0, nA, b, x, xt, n, &R[iLUs].res, &R[iLUs].fwd);
    cpS(); potrf(CUDA_R_64F, A); CK(cudaMemcpy(x, bS, n * 8, cudaMemcpyDeviceToDevice));
    CB(cusolverDnXpotrs(sh, prm, CUBLAS_FILL_MODE_LOWER, n, 1, CUDA_R_64F, A, n, CUDA_R_64F, x, n, dinfo));
    accuracy(S0, nS, bS, x, xt, n, &R[iCHd].res, &R[iCHd].fwd);
    cpSf(); potrf(CUDA_R_32F, Af); d2s<<<(n + 255) / 256, 256>>>(bS, bf, n);
    CB(cusolverDnXpotrs(sh, prm, CUBLAS_FILL_MODE_LOWER, n, 1, CUDA_R_32F, Af, n, CUDA_R_32F, bf, n, dinfo));
    s2d<<<(n + 255) / 256, 256>>>(bf, x, n); accuracy(S0, nS, bS, x, xt, n, &R[iCHs].res, &R[iCHs].fwd);
    for (int k = 0; k < 4; k++) { cpA(); irsrun(k); R[iIRS[k]].iter = it; accuracy(A0, nA, b, x, xt, n, &R[iIRS[k]].res, &R[iIRS[k]].fwd); }
    for (auto& r : R) { if (r.t.empty()) continue; Stats s = stats(r.t);
      printf("%s %d %.5f %.5f %.1f %.2e %.2e %d\n", r.name.c_str(), n, s.min, s.med, r.flops > 0 ? r.flops / s.min * 1e-9 : 0.0,
             r.res, r.fwd, r.iter); }
    fflush(stdout);
    cudaFree(A0); cudaFree(S0); cudaFree(A); cudaFree(Af); cudaFree(b); cudaFree(bS); cudaFree(xt); cudaFree(x); cudaFree(bf);
    cudaFree(ipiv); cudaFree(ipiv32); cudaFree(wdev); free(whost); cudaFree(W); cudaFree(U); cudaFree(VT);
  }
  return 0;
}
