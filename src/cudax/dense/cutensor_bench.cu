// cutensor_bench.cu: the tensor contraction C[m,u,n,v] = A[m,h,k,n] B[u,k,v,h] with cuTENSOR 2 in several
// precisions, and the same contraction done the old way (transpose, GEMM, transpose: "TTGT") with cuBLAS.
// Build: nvcc -O3 -arch=sm_121 -std=c++17 cutensor_bench.cu -I$SP/cutensor/include -L$SP/cutensor/lib
//        -l:libcutensor.so.2 -Xlinker -rpath=$SP/cutensor/lib -lcublas -o cutensor_bench
#include "dense_common.h"
#include <cmath>
#include <functional>
#include <cutensor.h>
#include <cublas_v2.h>
#include <cuda_fp16.h>

#define CT(x) do { cutensorStatus_t s_ = (x); if (s_ != CUTENSOR_STATUS_SUCCESS) { \
  fprintf(stderr, "cuTENSOR %s at %s:%d\n", cutensorGetErrorString(s_), __FILE__, __LINE__); exit(1); } } while (0)

__global__ void conv(const double* x, void* y, size_t n, int ty) {
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; if (i >= n) return;
  if (ty == 0) ((double*)y)[i] = x[i]; else if (ty == 1) ((float*)y)[i] = (float)x[i]; else ((__half*)y)[i] = __double2half(x[i]);
}
__global__ void err_acc(const void* d, int ty, const double* r, size_t n, double* acc) {
  __shared__ double s1[256], s2[256];
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; double e = 0, q = 0;
  if (i < n) { double v = ty == 0 ? ((const double*)d)[i] : ty == 1 ? ((const float*)d)[i] : (double)__half2float(((const __half*)d)[i]);
               e = (v - r[i]) * (v - r[i]); q = r[i] * r[i]; }
  s1[threadIdx.x] = e; s2[threadIdx.x] = q; __syncthreads();
  for (int w = 128; w > 0; w >>= 1) { if (threadIdx.x < w) { s1[threadIdx.x] += s1[threadIdx.x + w]; s2[threadIdx.x] += s2[threadIdx.x + w]; } __syncthreads(); }
  if (threadIdx.x == 0) { atomicAdd(acc, s1[0]); atomicAdd(acc + 1, s2[0]); }
}
// out = permutation of a 4-mode tensor `in` (first mode fastest): out mode j is in mode p[j]
__global__ void permute4(const float* in, float* out, int4 e, int4 p) {
  size_t n = (size_t)e.x * e.y * e.z * e.w, i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; if (i >= n) return;
  int ix[4], ex[4] = {e.x, e.y, e.z, e.w}, pp[4] = {p.x, p.y, p.z, p.w}; size_t r = i;
  for (int d = 0; d < 4; d++) { ix[d] = r % ex[d]; r /= ex[d]; }
  size_t o = 0; for (int j = 3; j >= 0; j--) o = o * ex[pp[j]] + ix[pp[j]];
  out[o] = in[i];
}

int main(int argc, char** argv) {
  int rounds = argc > 1 ? atoi(argv[1]) : 5;
  const int m = 96, n = 96, u = 96, v = 64, h = 64, k = 64;
  int32_t mA[] = {'m', 'h', 'k', 'n'}, mB[] = {'u', 'k', 'v', 'h'}, mC[] = {'m', 'u', 'n', 'v'};
  int64_t eA[] = {m, h, k, n}, eB[] = {u, k, v, h}, eC[] = {m, u, n, v};
  size_t nA = (size_t)m * h * k * n, nB = (size_t)u * k * v * h, nC = (size_t)m * u * n * v;
  double flops = 2.0 * m * n * u * v * h * k;
  cutensorHandle_t th; CT(cutensorCreate(&th)); cublasHandle_t bh; CB(cublasCreate(&bh));
  printf("# cuTENSOR %zu: C[m,u,n,v] = A[m,h,k,n] B[u,k,v,h], m=n=u=96, v=h=k=64, %.3g flop, rounds %d\n",
         cutensorGetVersion(), flops, rounds);
  printf("variant min_ms med_ms TFLOPS_best relerr_vs_fp64\n");
  double *A64, *B64, *C64; CK(cudaMalloc(&A64, nA * 8)); CK(cudaMalloc(&B64, nB * 8)); CK(cudaMalloc(&C64, nC * 8));
  fill_dev(A64, nA, 31); fill_dev(B64, nB, 32);
  struct V { const char* name; int ty; cudaDataType_t dt; cutensorComputeDescriptor_t cd; };
  V vs[] = {{"FP64", 0, CUDA_R_64F, CUTENSOR_COMPUTE_DESC_64F}, {"FP32", 1, CUDA_R_32F, CUTENSOR_COMPUTE_DESC_32F},
            {"TF32", 1, CUDA_R_32F, CUTENSOR_COMPUTE_DESC_TF32}, {"3xTF32", 1, CUDA_R_32F, CUTENSOR_COMPUTE_DESC_3XTF32},
            {"FP16", 2, CUDA_R_16F, CUTENSOR_COMPUTE_DESC_32F},
            {"FP32_9x16BF", 1, CUDA_R_32F, CUTENSOR_COMPUTE_DESC_9X16BF}, {"FP32_4x16F", 1, CUDA_R_32F, CUTENSOR_COMPUTE_DESC_4X16F},
            {"FP32_8xINT8", 1, CUDA_R_32F, CUTENSOR_COMPUTE_DESC_8XINT8}, {"FP64_8xINT8", 0, CUDA_R_64F, CUTENSOR_COMPUTE_DESC_8XINT8}};
  const int NV = 9; size_t es[] = {8, 4, 4, 4, 2, 4, 4, 4, 8}; bool ok[NV];
  void *A[NV], *B[NV], *C[NV], *W[NV]; uint64_t ws[NV]; cutensorPlan_t plan[NV];
  unsigned gA = (unsigned)((nA + 255) / 256), gB = (unsigned)((nB + 255) / 256), gC = (unsigned)((nC + 255) / 256);
  for (int i = 0; i < NV; i++) {
    CK(cudaMalloc(&A[i], nA * es[i])); CK(cudaMalloc(&B[i], nB * es[i])); CK(cudaMalloc(&C[i], nC * es[i]));
    conv<<<gA, 256>>>(A64, A[i], nA, vs[i].ty); conv<<<gB, 256>>>(B64, B[i], nB, vs[i].ty);
    cutensorTensorDescriptor_t dA, dB, dC;
    CT(cutensorCreateTensorDescriptor(th, &dA, 4, eA, nullptr, vs[i].dt, 128));
    CT(cutensorCreateTensorDescriptor(th, &dB, 4, eB, nullptr, vs[i].dt, 128));
    CT(cutensorCreateTensorDescriptor(th, &dC, 4, eC, nullptr, vs[i].dt, 128));
    cutensorOperationDescriptor_t op;
    cutensorStatus_t st = cutensorCreateContraction(th, &op, dA, mA, CUTENSOR_OP_IDENTITY, dB, mB, CUTENSOR_OP_IDENTITY,
                                 dC, mC, CUTENSOR_OP_IDENTITY, dC, mC, vs[i].cd);
    cutensorPlanPreference_t pref; CT(cutensorCreatePlanPreference(th, &pref, CUTENSOR_ALGO_DEFAULT, CUTENSOR_JIT_MODE_NONE));
    if (st == CUTENSOR_STATUS_SUCCESS) st = cutensorEstimateWorkspaceSize(th, op, pref, CUTENSOR_WORKSPACE_DEFAULT, &ws[i]);
    if (st == CUTENSOR_STATUS_SUCCESS) st = cutensorCreatePlan(th, &plan[i], op, pref, ws[i]);
    ok[i] = st == CUTENSOR_STATUS_SUCCESS; W[i] = nullptr;
    if (!ok[i]) printf("# %s: not supported (%s)\n", vs[i].name, cutensorGetErrorString(st));
    else CK(cudaMalloc(&W[i], std::max<uint64_t>(ws[i], 8)));
  }
  auto contract = [&](int i) {
    double a64 = 1, b64 = 0; float a32 = 1, b32 = 0;       // scalars follow the compute type
    const void* al = vs[i].ty == 0 ? (const void*)&a64 : (const void*)&a32; const void* be = vs[i].ty == 0 ? (const void*)&b64 : (const void*)&b32;
    CT(cutensorContract(th, plan[i], al, A[i], B[i], be, C[i], C[i], W[i], ws[i], 0)); };
  // TTGT in FP32: Ap[m,n,h,k] = A, Bp[h,k,u,v] = B, G[(m,n),(u,v)] = Ap Bp, C[m,u,n,v] = G
  float *Ap, *Bp, *G, *Ct; CK(cudaMalloc(&Ap, nA * 4)); CK(cudaMalloc(&Bp, nB * 4)); CK(cudaMalloc(&G, nC * 4)); CK(cudaMalloc(&Ct, nC * 4));
  auto ttgt = [&] {
    permute4<<<gA, 256>>>((float*)A[1], Ap, make_int4(m, h, k, n), make_int4(0, 3, 1, 2));
    permute4<<<gB, 256>>>((float*)B[1], Bp, make_int4(u, k, v, h), make_int4(3, 1, 0, 2));
    float one = 1, zero = 0;
    CB(cublasSgemm(bh, CUBLAS_OP_N, CUBLAS_OP_N, m * n, u * v, h * k, &one, Ap, m * n, Bp, h * k, &zero, G, m * n));
    permute4<<<gC, 256>>>(G, Ct, make_int4(m, n, u, v), make_int4(0, 2, 1, 3)); };
  std::vector<std::function<void()>> f; std::vector<const char*> names;
  std::vector<int> idx;   // variant index (NV = TTGT)
  for (int i = 0; i < NV; i++) if (ok[i]) { f.push_back([&, i] { contract(i); }); names.push_back(vs[i].name); idx.push_back(i); }
  f.push_back(ttgt); names.push_back("FP32_TTGT_cuBLAS"); idx.push_back(NV);
  int NF = (int)f.size(); std::vector<int> it(NF); std::vector<std::vector<double>> t(NF);
  for (int j = 0; j < NF; j++) it[j] = calibrate(f[j]);
  for (int r = 0; r < rounds; r++) for (int j = 0; j < NF; j++) t[j].push_back(time_dev(f[j], it[j]));
  contract(0); CK(cudaMemcpy(C64, C[0], nC * 8, cudaMemcpyDeviceToDevice));
  double* acc; CK(cudaMalloc(&acc, 16));
  for (int j = 0; j < NF; j++) {
    double e = 0;
    int q = idx[j];
    if (q > 0) { f[j](); CK(cudaMemset(acc, 0, 16));
      err_acc<<<gC, 256>>>(q < NV ? C[q] : Ct, q < NV ? vs[q].ty : 1, C64, nC, acc);
      double hh[2]; CK(cudaMemcpy(hh, acc, 16, cudaMemcpyDeviceToHost)); e = sqrt(hh[0] / hh[1]); }
    Stats s = stats(t[j]); printf("%s %.3f %.3f %.2f %.2e\n", names[j], s.min * 1e3, s.med * 1e3, flops / s.min * 1e-12, e);
  }
  return 0;
}
