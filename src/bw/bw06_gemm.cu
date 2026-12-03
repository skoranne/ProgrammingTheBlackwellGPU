// bw06_gemm.cu : driver for the GB10 GEMM progression of Chapter bw06.
//   ./bw06_gemm <kernel> <n> [reps]
// Square n x n x n problem, n a multiple of 128.  Every kernel is checked
// against cuBLAS on the same inputs; prints one line:
//   kernel n time_ms TFLOP/s max_rel_err
// SGEMM kernels:  naive tiled reg vec cpasync cpswz cublas_s
// tensor kernels: cp_f16 cp_bf16 cp_fp8 tma_f16 tma_bf16 tma_fp8
//                 swz_f16 swz_bf16 swz_fp8 (TMA kernel, grouped tile order)
//                 mc_f16 mc_bf16 mc_fp8 (cluster of 2 CTAs, TMA multicast of A)
//                 cl_f16 cl_bf16 cl_fp8 (same cluster protocol, no multicast)
//                 cublas_h cublas_bf cublaslt_fp8
// Build: nvcc -O3 -std=c++17 -arch=sm_121a bw06_gemm.cu -lcublas -lcublasLt -lcuda
#include "bw06_mma_kernels.cuh"
#include <cublasLt.h>
#include <string>

#define CL(x)                                                                    \
  do {                                                                           \
    cublasStatus_t s_ = (x);                                                     \
    if (s_ != CUBLAS_STATUS_SUCCESS) {                                           \
      fprintf(stderr, "%s:%d cuBLASLt error %d: %s\n", __FILE__, __LINE__,       \
              (int)s_, #x);                                                      \
      exit(3);                                                                   \
    }                                                                            \
  } while (0)

static void report(const std::string &k, int n, float ms, double err) {
  double tf = 2.0 * n * (double)n * n / (ms * 1e-3) / 1e12;
  printf("%-14s n=%5d  %9.3f ms  %7.2f TFLOP/s  max_rel_err %.3e  max|ref| %.2f\n", k.c_str(), n, ms,
         tf, err, g_maxref);
  fflush(stdout);
}

// row-major fp32 C = A*B with cuBLAS (column-major C' = B'A')
static void cublas_sgemm(cublasHandle_t h, const float *A, const float *B, float *C, int n) {
  const float one = 1, zero = 0;
  CB(cublasSgemm(h, CUBLAS_OP_N, CUBLAS_OP_N, n, n, n, &one, B, n, A, n, &zero, C, n));
}
// row-major C (fp32) = A (n x n) * Bt^T, Bt stored n x n row-major (TN GEMM)
static void cublas_tn(cublasHandle_t h, const void *A, const void *Bt, float *C, int n,
                      cudaDataType t) {
  const float one = 1, zero = 0;
  CB(cublasGemmEx(h, CUBLAS_OP_T, CUBLAS_OP_N, n, n, n, &one, Bt, t, n, A, t, n, &zero, C,
                  CUDA_R_32F, n, CUBLAS_COMPUTE_32F, CUBLAS_GEMM_DEFAULT));
}

struct LtFP8 {  // cuBLASLt FP8 (e4m3 x e4m3 -> fp32), TN layout
  cublasLtHandle_t lt;
  cublasLtMatmulDesc_t op;
  cublasLtMatrixLayout_t la, lb, lc;
  cublasLtMatmulHeuristicResult_t heur;
  void *ws;
  size_t wss = 32u << 20;
  bool ok = false;
  LtFP8(int n) {
    CL(cublasLtCreate(&lt));
    CL(cublasLtMatmulDescCreate(&op, CUBLAS_COMPUTE_32F, CUDA_R_32F));
    cublasOperation_t ta = CUBLAS_OP_T, tb = CUBLAS_OP_N;
    CL(cublasLtMatmulDescSetAttribute(op, CUBLASLT_MATMUL_DESC_TRANSA, &ta, sizeof ta));
    CL(cublasLtMatmulDescSetAttribute(op, CUBLASLT_MATMUL_DESC_TRANSB, &tb, sizeof tb));
    CL(cublasLtMatrixLayoutCreate(&la, CUDA_R_8F_E4M3, n, n, n));
    CL(cublasLtMatrixLayoutCreate(&lb, CUDA_R_8F_E4M3, n, n, n));
    CL(cublasLtMatrixLayoutCreate(&lc, CUDA_R_32F, n, n, n));
    CK(cudaMalloc(&ws, wss));
    cublasLtMatmulPreference_t pref;
    CL(cublasLtMatmulPreferenceCreate(&pref));
    CL(cublasLtMatmulPreferenceSetAttribute(pref, CUBLASLT_MATMUL_PREF_MAX_WORKSPACE_BYTES, &wss,
                                            sizeof wss));
    int nres = 0;
    cublasStatus_t st =
        cublasLtMatmulAlgoGetHeuristic(lt, op, la, lb, lc, lc, pref, 1, &heur, &nres);
    ok = (st == CUBLAS_STATUS_SUCCESS && nres > 0);
    if (!ok) fprintf(stderr, "cuBLASLt FP8: no algorithm (status %d, %d results)\n", (int)st, nres);
    cublasLtMatmulPreferenceDestroy(pref);
  }
  void run(const void *A, const void *Bt, float *C) {
    const float one = 1, zero = 0;
    CL(cublasLtMatmul(lt, op, &one, Bt, la, A, lb, &zero, C, lc, C, lc, &heur.algo, ws, wss, 0));
  }
};

template <int KIND> static void launch_cp(const void *A, const void *B, float *C, int n) {
  int smem = CP_ST * CP_STAGE_BYTES;
  CK(cudaFuncSetAttribute(mma_cpasync<KIND>, cudaFuncAttributeMaxDynamicSharedMemorySize, smem));
  mma_cpasync<KIND><<<dim3(n / MT_BN, n / MT_BM), 256, smem>>>((const uint8_t *)A,
                                                               (const uint8_t *)B, C, n, n, n);
}
template <int KIND, bool SWZ = false>
static void launch_tma(const CUtensorMap &ma, const CUtensorMap &mb, float *C, int n) {
  CK(cudaFuncSetAttribute(mma_tma<KIND, SWZ>, cudaFuncAttributeMaxDynamicSharedMemorySize,
                          TM_SMEM));
  mma_tma<KIND, SWZ><<<dim3(n / MT_BN, n / MT_BM), 288, TM_SMEM>>>(ma, mb, C, n, n, n);
}

template <int KIND, bool MC = true>
static void launch_tma_mc(const CUtensorMap &ma, const CUtensorMap &mb, float *C, int n) {
  CK(cudaFuncSetAttribute(mma_tma_mc<KIND, MC>, cudaFuncAttributeMaxDynamicSharedMemorySize,
                          TM_SMEM));
  mma_tma_mc<KIND, MC><<<dim3(n / MT_BN, n / MT_BM), 288, TM_SMEM>>>(ma, mb, C, n, n, n);
}

int main(int argc, char **argv) {
  if (argc < 3) {
    fprintf(stderr, "usage: %s kernel n [reps]\n", argv[0]);
    return 1;
  }
  std::string k = argv[1];
  int n = atoi(argv[2]), reps = argc > 3 ? atoi(argv[3]) : 5;
  if (n <= 0 || n % 128) {
    fprintf(stderr, "n must be a positive multiple of 128\n");
    return 1;
  }
  size_t nn = (size_t)n * n;
  cublasHandle_t h;
  CB(cublasCreate(&h));
  float *dC, *dR;
  CK(cudaMalloc(&dC, nn * 4));
  CK(cudaMalloc(&dR, nn * 4));
  CK(cudaMemset(dC, 0, nn * 4));
  bool sg = (k == "naive" || k == "tiled" || k == "reg" || k == "vec" || k == "cpasync" ||
             k == "cpswz" || k == "cublas_s");
  if (sg) {  // ------------------------------------------------ FP32
    std::vector<float> a(nn), b(nn);
    for (size_t i = 0; i < nn; i++) a[i] = hval(i), b[i] = hval(i + nn);
    float *dA, *dB;
    CK(cudaMalloc(&dA, nn * 4));
    CK(cudaMalloc(&dB, nn * 4));
    CK(cudaMemcpy(dA, a.data(), nn * 4, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(dB, b.data(), nn * 4, cudaMemcpyHostToDevice));
    cublas_sgemm(h, dA, dB, dR, n);
    CK(cudaDeviceSynchronize());
    float ms = 0;
    if (k == "naive")
      ms = time_best(reps, [&] { sg0_naive<<<dim3(n / 16, n / 16), dim3(16, 16)>>>(dA, dB, dC, n); });
    else if (k == "tiled")
      ms = time_best(reps, [&] { sg0_tiled<<<dim3(n / TS, n / TS), dim3(TS, TS)>>>(dA, dB, dC, n); });
    else if (k == "reg")
      ms = time_best(reps, [&] { sg1_regblock<<<dim3(n / 64, n / 64), 256>>>(dA, dB, dC, n); });
    else if (k == "vec")
      ms = time_best(reps, [&] { sg2_vec<<<dim3(n / 128, n / 128), 256>>>(dA, dB, dC, n); });
    else if (k == "cpasync")
      ms = time_best(reps, [&] { sg3_cpasync<false><<<dim3(n / 128, n / 128), 256>>>(dA, dB, dC, n); });
    else if (k == "cpswz")
      ms = time_best(reps, [&] { sg3_cpasync<true><<<dim3(n / 128, n / 128), 256>>>(dA, dB, dC, n); });
    else if (k == "cublas_s")
      ms = time_best(reps, [&] { cublas_sgemm(h, dA, dB, dC, n); });
    report(k, n, ms, max_rel_err(dC, dR, nn));
    CK(cudaFree(dA));
    CK(cudaFree(dB));
  } else {  // ------------------------------------------------ 16-bit / 8-bit
    int kind = (k.find("bf") != std::string::npos) ? 1 : (k.find("fp8") != std::string::npos) ? 2 : 0;
    std::vector<float> af(nn), bf(nn);  // values as the low-precision type sees them
    std::vector<uint8_t> a8, b8;
    std::vector<__half> ah, bh;
    std::vector<__nv_bfloat16> ab, bb;
    if (kind == 0) { ah.resize(nn); bh.resize(nn); }
    if (kind == 1) { ab.resize(nn); bb.resize(nn); }
    if (kind == 2) { a8.resize(nn); b8.resize(nn); ah.resize(nn); bh.resize(nn); }
    for (size_t i = 0; i < nn; i++) {
      float x = hval(i), y = hval(i + nn);  // B is stored transposed: Bt[j][k]
      if (kind == 0) { ah[i] = __float2half(x); bh[i] = __float2half(y); }
      if (kind == 1) { ab[i] = __float2bfloat16(x); bb[i] = __float2bfloat16(y); }
      if (kind == 2) {
        __nv_fp8_e4m3 p(x), q(y);
        a8[i] = p.__x; b8[i] = q.__x;
        ah[i] = __float2half((float)p); bh[i] = __float2half((float)q);  // exact in fp16
      }
    }
    size_t eb = kind == 2 ? 1 : 2;
    void *dA, *dB, *dAh = nullptr, *dBh = nullptr;
    CK(cudaMalloc(&dA, nn * eb));
    CK(cudaMalloc(&dB, nn * eb));
    const void *ha = kind == 0 ? (const void *)ah.data() : kind == 1 ? (const void *)ab.data() : a8.data();
    const void *hb = kind == 0 ? (const void *)bh.data() : kind == 1 ? (const void *)bb.data() : b8.data();
    CK(cudaMemcpy(dA, ha, nn * eb, cudaMemcpyHostToDevice));
    CK(cudaMemcpy(dB, hb, nn * eb, cudaMemcpyHostToDevice));
    // reference: cuBLAS GemmEx with fp32 accumulation; FP8 data checked through
    // their exact fp16 copies
    if (kind == 2) {
      CK(cudaMalloc(&dAh, nn * 2));
      CK(cudaMalloc(&dBh, nn * 2));
      CK(cudaMemcpy(dAh, ah.data(), nn * 2, cudaMemcpyHostToDevice));
      CK(cudaMemcpy(dBh, bh.data(), nn * 2, cudaMemcpyHostToDevice));
      cublas_tn(h, dAh, dBh, dR, n, CUDA_R_16F);
    } else {
      cublas_tn(h, dA, dB, dR, n, kind == 0 ? CUDA_R_16F : CUDA_R_16BF);
    }
    CK(cudaDeviceSynchronize());
    float ms = 0;
    if (k == "cp_f16") ms = time_best(reps, [&] { launch_cp<0>(dA, dB, dC, n); });
    else if (k == "cp_bf16") ms = time_best(reps, [&] { launch_cp<1>(dA, dB, dC, n); });
    else if (k == "cp_fp8") ms = time_best(reps, [&] { launch_cp<2>(dA, dB, dC, n); });
    else if (k.rfind("cl_", 0) == 0) {  // cluster of 2, no multicast (control)
      CUtensorMap ma = make_map(dA, n, n, kind, MT_BM / 2), mb = make_map(dB, n, n, kind);
      if (kind == 0) ms = time_best(reps, [&] { launch_tma_mc<0, false>(ma, mb, dC, n); });
      if (kind == 1) ms = time_best(reps, [&] { launch_tma_mc<1, false>(ma, mb, dC, n); });
      if (kind == 2) ms = time_best(reps, [&] { launch_tma_mc<2, false>(ma, mb, dC, n); });
    } else if (k.rfind("mc_", 0) == 0) {  // cluster of 2, A multicast
      CUtensorMap ma = make_map(dA, n, n, kind, MT_BM / 2), mb = make_map(dB, n, n, kind);
      if (kind == 0) ms = time_best(reps, [&] { launch_tma_mc<0>(ma, mb, dC, n); });
      if (kind == 1) ms = time_best(reps, [&] { launch_tma_mc<1>(ma, mb, dC, n); });
      if (kind == 2) ms = time_best(reps, [&] { launch_tma_mc<2>(ma, mb, dC, n); });
    } else if (k.rfind("swz_", 0) == 0) {  // step 6: grouped tile order
      CUtensorMap ma = make_map(dA, n, n, kind), mb = make_map(dB, n, n, kind);
      if (kind == 0) ms = time_best(reps, [&] { launch_tma<0, true>(ma, mb, dC, n); });
      if (kind == 1) ms = time_best(reps, [&] { launch_tma<1, true>(ma, mb, dC, n); });
      if (kind == 2) ms = time_best(reps, [&] { launch_tma<2, true>(ma, mb, dC, n); });
    } else if (k.rfind("tma_", 0) == 0) {
      CUtensorMap ma = make_map(dA, n, n, kind), mb = make_map(dB, n, n, kind);
      if (kind == 0) ms = time_best(reps, [&] { launch_tma<0>(ma, mb, dC, n); });
      if (kind == 1) ms = time_best(reps, [&] { launch_tma<1>(ma, mb, dC, n); });
      if (kind == 2) ms = time_best(reps, [&] { launch_tma<2>(ma, mb, dC, n); });
    } else if (k == "cublas_h") ms = time_best(reps, [&] { cublas_tn(h, dA, dB, dC, n, CUDA_R_16F); });
    else if (k == "cublas_bf") ms = time_best(reps, [&] { cublas_tn(h, dA, dB, dC, n, CUDA_R_16BF); });
    else if (k == "cublaslt_fp8") {
      LtFP8 lt(n);
      if (!lt.ok) return 5;
      ms = time_best(reps, [&] { lt.run(dA, dB, dC); });
    } else {
      fprintf(stderr, "unknown kernel %s\n", k.c_str());
      return 1;
    }
    report(k, n, ms, max_rel_err(dC, dR, nn));
    CK(cudaFree(dA));
    CK(cudaFree(dB));
    if (dAh) CK(cudaFree(dAh));
    if (dBh) CK(cudaFree(dBh));
  }
  CK(cudaFree(dC));
  CK(cudaFree(dR));
  CB(cublasDestroy(h));
  return 0;
}
