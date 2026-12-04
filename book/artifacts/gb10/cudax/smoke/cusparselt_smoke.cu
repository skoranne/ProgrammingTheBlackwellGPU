// cuSPARSELt: 2:4 structured-sparse FP16 matmul C = A(64x64, pruned) * B(64x64), checked against a dense host product
#include <cstdio>
#include <vector>
#include <cmath>
#include <cuda_fp16.h>
#include <cusparseLt.h>
#define CK(x) do { int e = (int)(x); if (e) { printf("cuSPARSELt FAIL %s -> %d\n", #x, e); return 1; } } while (0)
int main() {
  const int m = 64, n = 64, k = 64; std::vector<__half> A(m*k), B(k*n), C(m*n);
  for (int i = 0; i < m*k; i++) A[i] = __float2half((i % 7) * 0.1f); for (int i = 0; i < k*n; i++) B[i] = __float2half((i % 5) * 0.1f);
  __half *dA, *dB, *dC, *dAc; cudaMalloc(&dA, m*k*2); cudaMalloc(&dB, k*n*2); cudaMalloc(&dC, m*n*2);
  cudaMemcpy(dA, A.data(), m*k*2, cudaMemcpyHostToDevice); cudaMemcpy(dB, B.data(), k*n*2, cudaMemcpyHostToDevice); cudaMemset(dC, 0, m*n*2);
  cusparseLtHandle_t h; CK(cusparseLtInit(&h)); int ver; cusparseLtGetVersion(&h, &ver);
  cusparseLtMatDescriptor_t mA, mB, mC; auto o = CUSPARSE_ORDER_ROW;
  CK(cusparseLtStructuredDescriptorInit(&h, &mA, m, k, k, 16, CUDA_R_16F, o, CUSPARSELT_SPARSITY_50_PERCENT));
  CK(cusparseLtDenseDescriptorInit(&h, &mB, k, n, n, 16, CUDA_R_16F, o)); CK(cusparseLtDenseDescriptorInit(&h, &mC, m, n, n, 16, CUDA_R_16F, o));
  cusparseLtMatmulDescriptor_t md; auto op = CUSPARSE_OPERATION_NON_TRANSPOSE;
  CK(cusparseLtMatmulDescriptorInit(&h, &md, op, op, &mA, &mB, &mC, &mC, CUSPARSE_COMPUTE_32F));
  cusparseLtMatmulAlgSelection_t as; CK(cusparseLtMatmulAlgSelectionInit(&h, &as, &md, CUSPARSELT_MATMUL_ALG_DEFAULT));
  cusparseLtMatmulPlan_t p; CK(cusparseLtMatmulPlanInit(&h, &p, &md, &as));
  CK(cusparseLtSpMMAPrune(&h, &md, dA, dA, CUSPARSELT_PRUNE_SPMMA_TILE, 0));
  size_t cs, cbs; CK(cusparseLtSpMMACompressedSize(&h, &p, &cs, &cbs)); void *cbuf; cudaMalloc(&dAc, cs); cudaMalloc(&cbuf, cbs + 1);
  CK(cusparseLtSpMMACompress(&h, &p, dA, dAc, cbuf, 0)); size_t ws; CK(cusparseLtMatmulGetWorkspace(&h, &p, &ws)); void *w; cudaMalloc(&w, ws + 1);
  float al = 1, be = 0; CK(cusparseLtMatmul(&h, &p, &al, dAc, dB, &be, dC, dC, w, nullptr, 0));
  cudaMemcpy(A.data(), dA, m*k*2, cudaMemcpyDeviceToHost); cudaMemcpy(C.data(), dC, m*n*2, cudaMemcpyDeviceToHost);
  double err = 0; for (int i = 0; i < m; i++) for (int j = 0; j < n; j++) { double s = 0; for (int l = 0; l < k; l++) s += __half2float(A[i*k+l]) * __half2float(B[l*n+j]); err = fmax(err, fabs(s - __half2float(C[i*n+j]))); }
  printf("cuSPARSELt %s v%d 2:4 fp16 64^3 max err %.3g\n", err < 0.05 ? "PASS" : "FAIL", ver, err); return 0;
}
