// gemm_epilogue.cu: BF16 GEMM followed by bias + GELU (or ReLU), either fused into the cuBLASLt
// epilogue or done by a separate elementwise kernel after a plain GEMM.
// Build: nvcc -O3 -arch=sm_121 -std=c++17 gemm_epilogue.cu -lcublasLt -o gemm_epilogue
#include "dense_common.h"
#include <cmath>
#include <functional>
#include <string>
#include <cublasLt.h>
#include <cuda_bf16.h>

__global__ void to_bf16(const double* x, __nv_bfloat16* y, size_t n) {
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; if (i < n) y[i] = __double2bfloat16(x[i]);
}
// the separate epilogue: D[i,j] = gelu(D[i,j] + bias[i]), tanh form (the one cuBLASLt documents)
__global__ void bias_gelu(__nv_bfloat16* d, const __nv_bfloat16* bias, int m, size_t n) {
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; if (i >= n) return;
  float x = __bfloat162float(d[i]) + __bfloat162float(bias[i % m]);
  float g = 0.5f * x * (1.f + tanhf(0.7978845608f * (x + 0.044715f * x * x * x)));
  d[i] = __float2bfloat16(g);
}
__global__ void maxdiff(const __nv_bfloat16* a, const __nv_bfloat16* b, size_t n, float* out) {
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; if (i >= n) return;
  float d = fabsf(__bfloat162float(a[i]) - __bfloat162float(b[i]));
  atomicMax((int*)out, __float_as_int(d));   // valid for non-negative floats
}

int main(int argc, char** argv) {
  int rounds = argc > 1 ? atoi(argv[1]) : 5;
  cublasLtHandle_t lt; CB(cublasLtCreate(&lt));
  size_t wsz = 64 << 20; void* ws; CK(cudaMalloc(&ws, wsz));
  printf("# BF16 in/out, FP32 compute, D = epi(A^T B + bias); rounds %d\n", rounds);
  printf("n variant min_ms med_ms TFLOPS_best maxdiff_vs_separate\n");
  for (int n : {1024, 2048, 4096, 8192}) {
    size_t nn = (size_t)n * n; double* tmp; CK(cudaMalloc(&tmp, nn * 8));
    __nv_bfloat16 *A, *B, *bias, *D0, *D1, *D2, *D3;
    CK(cudaMalloc(&A, nn * 2)); CK(cudaMalloc(&B, nn * 2)); CK(cudaMalloc(&bias, n * 2));
    CK(cudaMalloc(&D0, nn * 2)); CK(cudaMalloc(&D1, nn * 2)); CK(cudaMalloc(&D2, nn * 2)); CK(cudaMalloc(&D3, nn * 2));
    unsigned g = (unsigned)((nn + 255) / 256);
    fill_dev(tmp, nn, 1); to_bf16<<<g, 256>>>(tmp, A, nn);
    fill_dev(tmp, nn, 2); to_bf16<<<g, 256>>>(tmp, B, nn);
    fill_dev(tmp, n, 3); to_bf16<<<(n + 255) / 256, 256>>>(tmp, bias, n); CK(cudaFree(tmp));
    cublasLtMatrixLayout_t la, lb, lc;
    CB(cublasLtMatrixLayoutCreate(&la, CUDA_R_16BF, n, n, n)); CB(cublasLtMatrixLayoutCreate(&lb, CUDA_R_16BF, n, n, n));
    CB(cublasLtMatrixLayoutCreate(&lc, CUDA_R_16BF, n, n, n));
    auto mk = [&](cublasLtEpilogue_t epi, cublasLtMatmulDesc_t& op, cublasLtMatmulAlgo_t& algo) {
      CB(cublasLtMatmulDescCreate(&op, CUBLAS_COMPUTE_32F, CUDA_R_32F));
      cublasOperation_t T = CUBLAS_OP_T, N = CUBLAS_OP_N;
      CB(cublasLtMatmulDescSetAttribute(op, CUBLASLT_MATMUL_DESC_TRANSA, &T, sizeof T));
      CB(cublasLtMatmulDescSetAttribute(op, CUBLASLT_MATMUL_DESC_TRANSB, &N, sizeof N));
      CB(cublasLtMatmulDescSetAttribute(op, CUBLASLT_MATMUL_DESC_EPILOGUE, &epi, sizeof epi));
      if (epi != CUBLASLT_EPILOGUE_DEFAULT) CB(cublasLtMatmulDescSetAttribute(op, CUBLASLT_MATMUL_DESC_BIAS_POINTER, &bias, sizeof bias));
      cublasLtMatmulPreference_t pref; CB(cublasLtMatmulPreferenceCreate(&pref));
      CB(cublasLtMatmulPreferenceSetAttribute(pref, CUBLASLT_MATMUL_PREF_MAX_WORKSPACE_BYTES, &wsz, sizeof wsz));
      cublasLtMatmulHeuristicResult_t h; int got = 0;
      CB(cublasLtMatmulAlgoGetHeuristic(lt, op, la, lb, lc, lc, pref, 1, &h, &got)); if (!got) { printf("no algo\n"); exit(1); }
      algo = h.algo; cublasLtMatmulPreferenceDestroy(pref);
    };
    cublasLtMatmulDesc_t op0, op1, op2; cublasLtMatmulAlgo_t al0, al1, al2;
    mk(CUBLASLT_EPILOGUE_DEFAULT, op0, al0); mk(CUBLASLT_EPILOGUE_GELU_BIAS, op1, al1); mk(CUBLASLT_EPILOGUE_RELU_BIAS, op2, al2);
    float one = 1, zero = 0;
    auto mm = [&](cublasLtMatmulDesc_t op, cublasLtMatmulAlgo_t& al, __nv_bfloat16* D) {
      CB(cublasLtMatmul(lt, op, &one, A, la, B, lb, &zero, D, lc, D, lc, &al, ws, wsz, 0)); };
    auto plain = [&] { mm(op0, al0, D0); };
    auto sep = [&] { mm(op0, al0, D1); bias_gelu<<<g, 256>>>(D1, bias, n, nn); };
    auto fgelu = [&] { mm(op1, al1, D2); };
    auto frelu = [&] { mm(op2, al2, D3); };
    const char* names[] = {"plain_gemm", "gemm+separate_bias_gelu", "fused_GELU_BIAS", "fused_RELU_BIAS"};
    std::function<void()> fs[] = {plain, sep, fgelu, frelu};
    int it[4]; std::vector<double> t[4];
    for (int v = 0; v < 4; v++) it[v] = calibrate(fs[v]);
    for (int r = 0; r < rounds; r++) for (int v = 0; v < 4; v++) t[v].push_back(time_dev(fs[v], it[v]));
    sep(); fgelu(); float* md; CK(cudaMalloc(&md, 4)); CK(cudaMemset(md, 0, 4));
    maxdiff<<<g, 256>>>(D1, D2, nn, md); float hmd; CK(cudaMemcpy(&hmd, md, 4, cudaMemcpyDeviceToHost));
    for (int v = 0; v < 4; v++) { Stats s = stats(t[v]);
      printf("%d %s %.4f %.4f %.2f %s\n", n, names[v], s.min * 1e3, s.med * 1e3, 2.0 * n * (double)n * n / s.min * 1e-12,
             v == 2 ? std::to_string(hmd).c_str() : "-"); }
    fflush(stdout);
    cudaFree(md); cudaFree(A); cudaFree(B); cudaFree(bias); cudaFree(D0); cudaFree(D1); cudaFree(D2); cudaFree(D3);
    cublasLtMatmulDescDestroy(op0); cublasLtMatmulDescDestroy(op1); cublasLtMatmulDescDestroy(op2);
    cublasLtMatrixLayoutDestroy(la); cublasLtMatrixLayoutDestroy(lb); cublasLtMatrixLayoutDestroy(lc);
  }
  return 0;
}
