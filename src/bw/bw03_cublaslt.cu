// bw03_cublaslt.cu : cuBLASLt GEMM on the GB10 in BF16, FP8 (E4M3) and NVFP4 / MXFP4
// (E2M1 with block scales).  Correctness: operands hold exactly representable values,
// all block scales are 1.0, 256 sampled outputs are compared with a double host reference.
//
// Build: nvcc -O3 -std=c++17 -arch=sm_121a -o bw03_cublaslt bw03_cublaslt.cu -lcublasLt
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <vector>
#include <cuda_runtime.h>
#include <cuda_bf16.h>
#include <cublasLt.h>

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { \
  fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); exit(1); } } while (0)
#define LK(x) do { cublasStatus_t s_ = (x); if (s_ != CUBLAS_STATUS_SUCCESS) { \
  fprintf(stderr, "cuBLAS status %d at %s:%d\n", (int)s_, __FILE__, __LINE__); return false; } } while (0)

static const float kE2M1[16] = {0.f, .5f, 1.f, 1.5f, 2.f, 3.f, 4.f, 6.f,
                                -0.f, -.5f, -1.f, -1.5f, -2.f, -3.f, -4.f, -6.f};
static uint8_t e4m3_code(float v) {   // exact for the values used (|v| <= 6, multiples of 0.5)
  if (v == 0) return 0;
  uint8_t s = v < 0 ? 0x80 : 0; v = fabsf(v);
  int e; float m = frexpf(v, &e);  // v = m 2^e, m in [0.5,1)
  int E = e - 1 + 7; int M = (int)lrintf((m * 2 - 1) * 8);
  return s | (uint8_t)(E << 3) | (uint8_t)M;
}
static inline float bf2f(uint16_t h) { uint32_t u = (uint32_t)h << 16; float f; memcpy(&f, &u, 4); return f; }

enum Mode { BF16, FP8, NVFP4, MXFP4 };
static const char* mname[] = {"bf16 x bf16 -> f32", "e4m3 x e4m3 -> f32", "nvfp4 (e2m1, ue4m3/16) -> f32", "mxfp4 (e2m1, ue8m0/32) -> f32"};

static bool run(cublasLtHandle_t lt, Mode mode, int M, int N, int K, int reps, void* ws, size_t wsz) {
  // values: index into kE2M1 so every format represents them exactly
  std::vector<uint8_t> ca((size_t)M * K), cb((size_t)K * N);
  uint32_t x = 2463534242u ^ (uint32_t)mode;
  auto rnd = [&]() { x ^= x << 13; x ^= x >> 17; x ^= x << 5; return x; };
  for (auto& c : ca) c = rnd() & 15;
  for (auto& c : cb) c = rnd() & 15;
  size_t abytes, bbytes; cudaDataType_t ty;
  std::vector<uint8_t> ha, hb;
  if (mode == BF16) {
    ty = CUDA_R_16BF; abytes = (size_t)M * K * 2; bbytes = (size_t)K * N * 2;
    ha.resize(abytes); hb.resize(bbytes);
    for (size_t i = 0; i < ca.size(); ++i) { uint16_t h = __bfloat16_as_ushort(__float2bfloat16(kE2M1[ca[i]])); memcpy(&ha[2 * i], &h, 2); }
    for (size_t i = 0; i < cb.size(); ++i) { uint16_t h = __bfloat16_as_ushort(__float2bfloat16(kE2M1[cb[i]])); memcpy(&hb[2 * i], &h, 2); }
  } else if (mode == FP8) {
    ty = CUDA_R_8F_E4M3; abytes = (size_t)M * K; bbytes = (size_t)K * N;
    ha.resize(abytes); hb.resize(bbytes);
    for (size_t i = 0; i < ca.size(); ++i) ha[i] = e4m3_code(kE2M1[ca[i]]);
    for (size_t i = 0; i < cb.size(); ++i) hb[i] = e4m3_code(kE2M1[cb[i]]);
  } else {
    ty = CUDA_R_4F_E2M1; abytes = (size_t)M * K / 2; bbytes = (size_t)K * N / 2;
    ha.assign(abytes, 0); hb.assign(bbytes, 0);
    for (size_t i = 0; i < ca.size(); ++i) ha[i / 2] |= ca[i] << (4 * (i & 1));   // element 2j in the low nibble
    for (size_t i = 0; i < cb.size(); ++i) hb[i / 2] |= cb[i] << (4 * (i & 1));
  }
  // A is stored K x M column-major (op(A) = A^T, the "TN" form FP8/FP4 require), B is K x N, D is M x N
  void *dA, *dB, *dD, *dSA = nullptr, *dSB = nullptr;
  CK(cudaMalloc(&dA, abytes)); CK(cudaMalloc(&dB, bbytes)); CK(cudaMalloc(&dD, (size_t)M * N * 4));
  CK(cudaMemcpy(dA, ha.data(), abytes, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(dB, hb.data(), bbytes, cudaMemcpyHostToDevice));
  CK(cudaMemset(dD, 0, (size_t)M * N * 4));
  int vec = mode == NVFP4 ? 16 : 32;
  if (mode == NVFP4 || mode == MXFP4) {   // scale tensors, padded to 128 x 4 tiles, all 1.0
    size_t sa = (size_t)((M + 127) / 128 * 128) * ((K / vec + 3) / 4 * 4);
    size_t sb = (size_t)((N + 127) / 128 * 128) * ((K / vec + 3) / 4 * 4);
    uint8_t one = mode == NVFP4 ? 0x38 : 0x7F;
    CK(cudaMalloc(&dSA, sa)); CK(cudaMalloc(&dSB, sb));
    CK(cudaMemset(dSA, one, sa)); CK(cudaMemset(dSB, one, sb));
  }
  cublasLtMatmulDesc_t op; cublasLtMatrixLayout_t la, lb, ld;
  LK(cublasLtMatmulDescCreate(&op, CUBLAS_COMPUTE_32F, CUDA_R_32F));
  cublasOperation_t ta = CUBLAS_OP_T, tb = CUBLAS_OP_N;
  LK(cublasLtMatmulDescSetAttribute(op, CUBLASLT_MATMUL_DESC_TRANSA, &ta, sizeof(ta)));
  LK(cublasLtMatmulDescSetAttribute(op, CUBLASLT_MATMUL_DESC_TRANSB, &tb, sizeof(tb)));
  if (mode == NVFP4 || mode == MXFP4) {
    cublasLtMatmulMatrixScale_t sm = mode == NVFP4 ? CUBLASLT_MATMUL_MATRIX_SCALE_VEC16_UE4M3
                                                   : CUBLASLT_MATMUL_MATRIX_SCALE_VEC32_UE8M0;
    LK(cublasLtMatmulDescSetAttribute(op, CUBLASLT_MATMUL_DESC_A_SCALE_MODE, &sm, sizeof(sm)));
    LK(cublasLtMatmulDescSetAttribute(op, CUBLASLT_MATMUL_DESC_B_SCALE_MODE, &sm, sizeof(sm)));
    LK(cublasLtMatmulDescSetAttribute(op, CUBLASLT_MATMUL_DESC_A_SCALE_POINTER, &dSA, sizeof(dSA)));
    LK(cublasLtMatmulDescSetAttribute(op, CUBLASLT_MATMUL_DESC_B_SCALE_POINTER, &dSB, sizeof(dSB)));
  }
  LK(cublasLtMatrixLayoutCreate(&la, ty, K, M, K));
  LK(cublasLtMatrixLayoutCreate(&lb, ty, K, N, K));
  LK(cublasLtMatrixLayoutCreate(&ld, CUDA_R_32F, M, N, M));
  cublasLtMatmulPreference_t pref; LK(cublasLtMatmulPreferenceCreate(&pref));
  LK(cublasLtMatmulPreferenceSetAttribute(pref, CUBLASLT_MATMUL_PREF_MAX_WORKSPACE_BYTES, &wsz, sizeof(wsz)));
  cublasLtMatmulHeuristicResult_t h[8]; int nh = 0;
  cublasStatus_t hs = cublasLtMatmulAlgoGetHeuristic(lt, op, la, lb, ld, ld, pref, 8, h, &nh);
  if (hs != CUBLAS_STATUS_SUCCESS || nh == 0) {   // probe: is any output type accepted?
    for (cudaDataType_t dt : {CUDA_R_16BF, CUDA_R_16F}) {
      cublasLtMatrixLayout_t l2; int n2 = 0;
      if (cublasLtMatrixLayoutCreate(&l2, dt, M, N, M) != CUBLAS_STATUS_SUCCESS) continue;
      cublasStatus_t s2 = cublasLtMatmulAlgoGetHeuristic(lt, op, la, lb, l2, l2, pref, 8, h, &n2);
      printf("  probe output %s: status %d, %d algorithms\n", dt == CUDA_R_16BF ? "bf16" : "f16", (int)s2, n2);
      cublasLtMatrixLayoutDestroy(l2);
    }
    printf("%-32s M=N=K=%d  no algorithm (status %d, %d results)\n", mname[mode], M, (int)hs, nh);
    return false;
  }
  float alpha = 1.f, beta = 0.f;
  cudaEvent_t e0, e1; CK(cudaEventCreate(&e0)); CK(cudaEventCreate(&e1));
  float best = 1e30f; int besti = -1;
  for (int a = 0; a < nh; ++a) {        // try every returned algorithm, keep the fastest
    if (cublasLtMatmul(lt, op, &alpha, dA, la, dB, lb, &beta, dD, ld, dD, ld, &h[a].algo, ws, wsz, 0) != CUBLAS_STATUS_SUCCESS) continue;
    CK(cudaDeviceSynchronize());
    for (int r = 0; r < reps; ++r) {
      CK(cudaEventRecord(e0));
      LK(cublasLtMatmul(lt, op, &alpha, dA, la, dB, lb, &beta, dD, ld, dD, ld, &h[a].algo, ws, wsz, 0));
      CK(cudaEventRecord(e1)); CK(cudaEventSynchronize(e1));
      float ms; CK(cudaEventElapsedTime(&ms, e0, e1));
      if (ms < best) { best = ms; besti = a; }
    }
  }
  // final run with the best algorithm, then check 256 samples
  LK(cublasLtMatmul(lt, op, &alpha, dA, la, dB, lb, &beta, dD, ld, dD, ld, &h[besti].algo, ws, wsz, 0));
  CK(cudaDeviceSynchronize());
  std::vector<float> hd((size_t)M * N);
  CK(cudaMemcpy(hd.data(), dD, hd.size() * 4, cudaMemcpyDeviceToHost));
  double maxrel = 0;
  for (int s = 0; s < 256; ++s) {
    int m = rnd() % M, n = rnd() % N; double ref = 0, mag = 0;
    for (int k = 0; k < K; ++k) { double p = (double)kE2M1[ca[(size_t)m * K + k]] * kE2M1[cb[(size_t)n * K + k]]; ref += p; mag += fabs(p); }
    maxrel = fmax(maxrel, fabs(hd[(size_t)n * M + m] - ref) / fmax(mag, 1.0));
  }
  double tf = 2.0 * M * N * K / (best * 1e-3) / 1e12;
  printf("%-32s M=N=K=%5d  %3d algos  best %8.3f ms  %7.1f TFLOP/s  max err/sum|p| %.2e  %s\n",
         mname[mode], M, nh, best, tf, maxrel, maxrel < 1e-5 ? "PASS" : "FAIL");
  fflush(stdout);
  cublasLtMatmulPreferenceDestroy(pref); cublasLtMatrixLayoutDestroy(la); cublasLtMatrixLayoutDestroy(lb);
  cublasLtMatrixLayoutDestroy(ld); cublasLtMatmulDescDestroy(op);
  cudaFree(dA); cudaFree(dB); cudaFree(dD); if (dSA) cudaFree(dSA); if (dSB) cudaFree(dSB);
  cudaEventDestroy(e0); cudaEventDestroy(e1);
  return true;
}

int main(int argc, char** argv) {
  int maxn = argc > 1 ? atoi(argv[1]) : 8192;
  int reps = argc > 2 ? atoi(argv[2]) : 5;
  cublasLtHandle_t lt; if (cublasLtCreate(&lt) != CUBLAS_STATUS_SUCCESS) { fprintf(stderr, "cublasLtCreate failed\n"); return 1; }
  printf("cublasLt version %zu\n", cublasLtGetVersion());
  size_t wsz = 64ull << 20; void* ws; CK(cudaMalloc(&ws, wsz));
  for (int n = 256; n <= maxn; n *= 2)
    for (Mode m : {BF16, FP8, NVFP4, MXFP4}) run(lt, m, n, n, n, reps, ws, wsz);
  cudaFree(ws); cublasLtDestroy(lt);
  return 0;
}
