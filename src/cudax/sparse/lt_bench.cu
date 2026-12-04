// lt_bench.cu: cuSPARSELt 2:4 structured-sparse FP16 matmul C = A B (A pruned to 2:4, row major)
// against the dense cuBLAS FP16 GEMM (FP32 accumulation) of the same, pruned A.
// usage: lt_bench <m> <n> <k> <rounds>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <cmath>
#include <algorithm>
#include <cuda_fp16.h>
#include <cublas_v2.h>
#include <cusparseLt.h>
#define CK(x) do { int e_ = (int)(x); if (e_) { printf("ERROR %s -> %d (line %d)\n", #x, e_, __LINE__); exit(1); } } while (0)

template <class F> static void timeit(const char *what, int rounds, double flops, F f, double &best) {
  cudaEvent_t e0, e1; cudaEventCreate(&e0); cudaEventCreate(&e1); std::vector<float> t;
  for (int i = 0; i < 3; i++) f(); cudaDeviceSynchronize();
  int reps = 10;
  for (int r = 0; r < rounds; r++) {
    cudaEventRecord(e0); for (int i = 0; i < reps; i++) f(); cudaEventRecord(e1); cudaEventSynchronize(e1);
    float ms; cudaEventElapsedTime(&ms, e0, e1); t.push_back(ms / reps);
  }
  std::sort(t.begin(), t.end()); best = t[0];
  printf("%-8s min %.4f ms med %.4f ms  TFLOPs(dense-equivalent) %.1f\n", what, t[0], t[t.size() / 2], flops / (t[0] * 1e-3) / 1e12);
}

int main(int argc, char **argv) {
  int m = atoi(argv[1]), n = atoi(argv[2]), k = atoi(argv[3]), rounds = atoi(argv[4]);
  size_t sA = (size_t)m * k, sB = (size_t)k * n, sC = (size_t)m * n;
  std::vector<__half> hA(sA), hB(sB);
  srand(1);
  for (auto &v : hA) v = __float2half((rand() % 2001 - 1000) / 1000.0f);
  for (auto &v : hB) v = __float2half((rand() % 2001 - 1000) / 1000.0f);
  __half *dA, *dB, *dC, *dD, *dAc;
  CK(cudaMalloc(&dA, sA * 2)); CK(cudaMalloc(&dB, sB * 2)); CK(cudaMalloc(&dC, sC * 2)); CK(cudaMalloc(&dD, sC * 2));
  cudaMemcpy(dA, hA.data(), sA * 2, cudaMemcpyHostToDevice); cudaMemcpy(dB, hB.data(), sB * 2, cudaMemcpyHostToDevice);
  double flops = 2.0 * m * n * k;
  printf("m %d n %d k %d\n", m, n, k);
  // ---- cuSPARSELt: handle, descriptors, plan; prune, compress, search, matmul -------------
  cusparseLtHandle_t h; CK(cusparseLtInit(&h));
  cusparseLtMatDescriptor_t mA, mB, mC; auto ord = CUSPARSE_ORDER_ROW;
  CK(cusparseLtStructuredDescriptorInit(&h, &mA, m, k, k, 16, CUDA_R_16F, ord, CUSPARSELT_SPARSITY_50_PERCENT));
  CK(cusparseLtDenseDescriptorInit(&h, &mB, k, n, n, 16, CUDA_R_16F, ord));
  CK(cusparseLtDenseDescriptorInit(&h, &mC, m, n, n, 16, CUDA_R_16F, ord));
  cusparseLtMatmulDescriptor_t md; auto opN = CUSPARSE_OPERATION_NON_TRANSPOSE;
  CK(cusparseLtMatmulDescriptorInit(&h, &md, opN, opN, &mA, &mB, &mC, &mC, CUSPARSE_COMPUTE_32F));
  cusparseLtMatmulAlgSelection_t as; CK(cusparseLtMatmulAlgSelectionInit(&h, &as, &md, CUSPARSELT_MATMUL_ALG_DEFAULT));
  cusparseLtMatmulPlan_t plan; CK(cusparseLtMatmulPlanInit(&h, &plan, &md, &as));
  cudaEvent_t e0, e1; cudaEventCreate(&e0); cudaEventCreate(&e1); float ms_prune, ms_comp;
  cudaEventRecord(e0);
  CK(cusparseLtSpMMAPrune(&h, &md, dA, dA, CUSPARSELT_PRUNE_SPMMA_TILE, 0));   // in place: A becomes 2:4
  cudaEventRecord(e1); cudaEventSynchronize(e1); cudaEventElapsedTime(&ms_prune, e0, e1);
  int *dvalid; cudaMalloc(&dvalid, 4); int valid = 1;
  CK(cusparseLtSpMMAPruneCheck(&h, &md, dA, dvalid, 0)); cudaMemcpy(&valid, dvalid, 4, cudaMemcpyDeviceToHost);
  size_t cs, cbs; CK(cusparseLtSpMMACompressedSize(&h, &plan, &cs, &cbs));
  void *cbuf; CK(cudaMalloc(&dAc, cs)); CK(cudaMalloc(&cbuf, cbs + 8));
  cudaEventRecord(e0);
  CK(cusparseLtSpMMACompress(&h, &plan, dA, dAc, cbuf, 0));
  cudaEventRecord(e1); cudaEventSynchronize(e1); cudaEventElapsedTime(&ms_comp, e0, e1);
  size_t ws; CK(cusparseLtMatmulGetWorkspace(&h, &plan, &ws)); void *dws; CK(cudaMalloc(&dws, ws + 8));
  float al = 1, be = 0;
  CK(cusparseLtMatmulSearch(&h, &plan, &al, dAc, dB, &be, dC, dC, dws, nullptr, 0));   // picks the fastest kernel
  CK(cusparseLtMatmulGetWorkspace(&h, &plan, &ws)); cudaFree(dws); CK(cudaMalloc(&dws, ws + 8));
  int algid; size_t sz; cusparseLtMatmulAlgGetAttribute(&h, &as, CUSPARSELT_MATMUL_ALG_CONFIG_ID, &algid, sizeof(algid));
  printf("prune %.3f ms (check %s) compress %.3f ms compressed A %.1f MB (dense %.1f MB) alg %d\n", ms_prune,
         valid == 0 ? "ok" : "FAILED", ms_comp, cs / 1e6, sA * 2 / 1e6, algid); (void)sz;
  double tsp, tdn;
  timeit("2:4", rounds, flops, [&] { cusparseLtMatmul(&h, &plan, &al, dAc, dB, &be, dC, dC, dws, nullptr, 0); }, tsp);
  // ---- dense cuBLAS on the same pruned A (row-major C = A B is column-major C^T = B^T A^T) ----
  cublasHandle_t bh; CK(cublasCreate(&bh));
  timeit("dense", rounds, flops, [&] {
    cublasGemmEx(bh, CUBLAS_OP_N, CUBLAS_OP_N, n, m, k, &al, dB, CUDA_R_16F, n, dA, CUDA_R_16F, k, &be, dD, CUDA_R_16F, n,
                 CUBLAS_COMPUTE_32F, CUBLAS_GEMM_DEFAULT); }, tdn);
  std::vector<__half> c1(sC), c2(sC);
  cudaMemcpy(c1.data(), dC, sC * 2, cudaMemcpyDeviceToHost); cudaMemcpy(c2.data(), dD, sC * 2, cudaMemcpyDeviceToHost);
  double e = 0, mx = 0;
  for (size_t i = 0; i < sC; i++) { e = std::max(e, (double)std::fabs(__half2float(c1[i]) - __half2float(c2[i]))); mx = std::max(mx, (double)std::fabs(__half2float(c2[i]))); }
  printf("SUMMARY m %d n %d k %d sparse_ms %.4f dense_ms %.4f speedup %.2f max|C_lt - C_blas| %.3e (max|C| %.1f)\n", m, n, k, tsp, tdn,
         tdn / tsp, e, mx);
  return 0;
}
