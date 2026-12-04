// gemm_prec.cu: cuBLASLt matrix product C = A^T B in every precision the GB10 offers
// (FP64, FP32, TF32, BF16, FP16 with FP32 and FP16 accumulation, FP8 E4M3, INT8, NVFP4),
// throughput over n and accuracy against an FP64 product of the unquantized inputs.
// Build: nvcc -O3 -arch=sm_121 -std=c++17 gemm_prec.cu -lcublasLt -lcublas -o gemm_prec
#include "dense_common.h"
#include <cmath>
#include <cstring>
#include <string>
#include <cublasLt.h>
#include <cublas_v2.h>
#include <cuda_fp16.h>
#include <cuda_bf16.h>
#include <cuda_fp8.h>
#include <cuda_fp4.h>

enum Kind { F64, F32, F16, BF16, E4M3, I8, I32, FP4 };
static size_t bytes_of(Kind k, size_t n) {
  switch (k) { case F64: return 8 * n; case F32: case I32: return 4 * n; case F16: case BF16: return 2 * n;
               case E4M3: case I8: return n; case FP4: return n / 2; } return 0; }
static cudaDataType_t cuda_type(Kind k) {
  switch (k) { case F64: return CUDA_R_64F; case F32: return CUDA_R_32F; case F16: return CUDA_R_16F;
               case BF16: return CUDA_R_16BF; case E4M3: return CUDA_R_8F_E4M3; case I8: return CUDA_R_8I;
               case I32: return CUDA_R_32I; case FP4: return CUDA_R_4F_E2M1; } return CUDA_R_32F; }

// quantize x*s into the input type
__global__ void quant(const double* x, void* y, size_t n, Kind k, double s) {
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; if (i >= n) return;
  double v = x[i] * s;
  switch (k) {
    case F64: ((double*)y)[i] = v; break;
    case F32: ((float*)y)[i] = (float)v; break;
    case F16: ((__half*)y)[i] = __double2half(v); break;
    case BF16: ((__nv_bfloat16*)y)[i] = __double2bfloat16(v); break;
    case E4M3: ((__nv_fp8_e4m3*)y)[i] = __nv_fp8_e4m3(v); break;
    case I8: ((signed char*)y)[i] = (signed char)lrint(v); break;
    case FP4: if (i % 2 == 0) ((__nv_fp4x2_e2m1*)y)[i / 2] = __nv_fp4x2_e2m1(float2{(float)v, (float)(x[i + 1] * s)}); break;
    default: break;
  }
}
// relative Frobenius error of post * D against the FP64 reference
__global__ void err_acc(const void* d, Kind k, const double* r, size_t n, double post, double* acc) {
  __shared__ double s1[256], s2[256];
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; double e = 0, q = 0;
  if (i < n) {
    double v = 0;
    switch (k) { case F64: v = ((const double*)d)[i]; break; case F32: v = ((const float*)d)[i]; break;
                 case F16: v = __half2float(((const __half*)d)[i]); break;
                 case BF16: v = __bfloat162float(((const __nv_bfloat16*)d)[i]); break;
                 case I32: v = ((const int*)d)[i]; break; default: break; }
    v *= post; e = (v - r[i]) * (v - r[i]); q = r[i] * r[i];
  }
  s1[threadIdx.x] = e; s2[threadIdx.x] = q; __syncthreads();
  for (int w = 128; w > 0; w >>= 1) { if (threadIdx.x < w) { s1[threadIdx.x] += s1[threadIdx.x + w]; s2[threadIdx.x] += s2[threadIdx.x + w]; } __syncthreads(); }
  if (threadIdx.x == 0) { atomicAdd(acc, s1[0]); atomicAdd(acc + 1, s2[0]); }
}

struct Variant { const char* name; Kind in, out; cublasComputeType_t ct; Kind scale; double qs, alpha, post; bool gemmex = false; };
// qs: input scaling before quantization; alpha: GEMM alpha; post: factor applied to D for the error check
static const Variant V[] = {
  {"FP64",       F64,  F64,  CUBLAS_COMPUTE_64F,           F64, 1, 1, 1},
  {"FP32",       F32,  F32,  CUBLAS_COMPUTE_32F,           F32, 1, 1, 1},
  {"TF32",       F32,  F32,  CUBLAS_COMPUTE_32F_FAST_TF32, F32, 1, 1, 1},
  {"BF16",       BF16, BF16, CUBLAS_COMPUTE_32F,           F32, 1, 1, 1},
  {"FP16",       F16,  F16,  CUBLAS_COMPUTE_32F,           F32, 1, 1, 1},
  {"FP16acc16",  F16,  F16,  CUBLAS_COMPUTE_16F,           F16, 1, 1, 1},
  {"FP8e4m3",    E4M3, BF16, CUBLAS_COMPUTE_32F,           F32, 1, 1, 1},
  {"INT8",       I8,   I32,  CUBLAS_COMPUTE_32I,           I32, 127, 1, 1.0 / (127.0 * 127.0)},
  {"NVFP4",      FP4,  BF16, CUBLAS_COMPUTE_32F,           F32, 6, 1.0 / 36, 1},
  // emulated FP64 (fixed-point slices on the integer tensor cores) and FP32 (3 BF16 terms): cublasGemmEx, strategy EAGER
  {"FP64emu",    F64,  F64,  CUBLAS_COMPUTE_64F_EMULATED_FIXEDPOINT, F64, 1, 1, 1, true},
  {"FP32emuBF16x9", F32, F32, CUBLAS_COMPUTE_32F_EMULATED_16BFX9,   F32, 1, 1, 1, true},
};
static const int NV = sizeof(V) / sizeof(V[0]);

struct Plan { bool ok = false; cublasLtMatmulDesc_t op; cublasLtMatrixLayout_t a, b, c; cublasLtMatmulAlgo_t algo;
              void *A, *B, *D, *sa = nullptr, *sb = nullptr; unsigned char alpha[8], beta[8]; };

int main(int argc, char** argv) {
  std::vector<int> sizes = {1024, 2048, 4096, 8192};
  int rounds = 5; if (argc > 1) rounds = atoi(argv[1]);
  bool nn_layout = argc > 2 && std::string(argv[2]) == "NN";   // A not transposed (FP8/INT8/FP4 need TN)
  cublasLtHandle_t lt; CB(cublasLtCreate(&lt));
  cublasHandle_t bh; CB(cublasCreate(&bh));
  cublasHandle_t eh; CB(cublasCreate(&eh)); CB(cublasSetEmulationStrategy(eh, CUBLAS_EMULATION_STRATEGY_EAGER));
  size_t wsz = 64 << 20; void* ws; CK(cudaMalloc(&ws, wsz));
  cudaDeviceProp p; CK(cudaGetDeviceProperties(&p, 0));
  printf("# device %s sm_%d%d cublasLt %zu rounds %d layout %s\n", p.name, p.major, p.minor, cublasLtGetVersion(), rounds,
         nn_layout ? "NN (TN for FP8/INT8/NVFP4)" : "TN");
  printf("variant n min_ms med_ms best_TFLOPS med_TFLOPS relerr\n");
  for (int n : sizes) {
    size_t nn = (size_t)n * n;
    double *X, *Y, *R, *RN = nullptr; CK(cudaMalloc(&X, nn * 8)); CK(cudaMalloc(&Y, nn * 8)); CK(cudaMalloc(&R, nn * 8));
    fill_dev(X, nn, 1); fill_dev(Y, nn, 2);
    { double one = 1, zero = 0;   // FP64 reference R = X^T Y (column major, k = n)
      CB(cublasDgemm(bh, CUBLAS_OP_T, CUBLAS_OP_N, n, n, n, &one, X, n, Y, n, &zero, R, n));
      if (nn_layout) { CK(cudaMalloc(&RN, nn * 8)); CB(cublasDgemm(bh, CUBLAS_OP_N, CUBLAS_OP_N, n, n, n, &one, X, n, Y, n, &zero, RN, n)); }
      CK(cudaDeviceSynchronize()); }
    Plan P[NV];
    for (int v = 0; v < NV; v++) {
      const Variant& w = V[v]; Plan& q = P[v];
      CK(cudaMalloc(&q.A, bytes_of(w.in, nn))); CK(cudaMalloc(&q.B, bytes_of(w.in, nn))); CK(cudaMalloc(&q.D, bytes_of(w.out, nn)));
      quant<<<(unsigned)((nn + 255) / 256), 256>>>(X, q.A, nn, w.in, w.qs);
      quant<<<(unsigned)((nn + 255) / 256), 256>>>(Y, q.B, nn, w.in, w.qs); CK(cudaGetLastError());
      CB(cublasLtMatmulDescCreate(&q.op, w.ct, cuda_type(w.scale)));
      cublasOperation_t N = CUBLAS_OP_N;
      cublasOperation_t T = (nn_layout && w.in != E4M3 && w.in != I8 && w.in != FP4) ? CUBLAS_OP_N : CUBLAS_OP_T;
      CB(cublasLtMatmulDescSetAttribute(q.op, CUBLASLT_MATMUL_DESC_TRANSA, &T, sizeof T));
      CB(cublasLtMatmulDescSetAttribute(q.op, CUBLASLT_MATMUL_DESC_TRANSB, &N, sizeof N));
      if (w.in == FP4) {     // block scaling: one UE4M3 scale per 16 elements, all set to 1.0 (0x38)
        int mode = CUBLASLT_MATMUL_MATRIX_SCALE_VEC16_UE4M3; size_t ns = nn / 16;
        CK(cudaMalloc(&q.sa, ns)); CK(cudaMalloc(&q.sb, ns)); CK(cudaMemset(q.sa, 0x38, ns)); CK(cudaMemset(q.sb, 0x38, ns));
        CB(cublasLtMatmulDescSetAttribute(q.op, CUBLASLT_MATMUL_DESC_A_SCALE_MODE, &mode, sizeof mode));
        CB(cublasLtMatmulDescSetAttribute(q.op, CUBLASLT_MATMUL_DESC_B_SCALE_MODE, &mode, sizeof mode));
        CB(cublasLtMatmulDescSetAttribute(q.op, CUBLASLT_MATMUL_DESC_A_SCALE_POINTER, &q.sa, sizeof q.sa));
        CB(cublasLtMatmulDescSetAttribute(q.op, CUBLASLT_MATMUL_DESC_B_SCALE_POINTER, &q.sb, sizeof q.sb));
      }
      CB(cublasLtMatrixLayoutCreate(&q.a, cuda_type(w.in), n, n, n));
      CB(cublasLtMatrixLayoutCreate(&q.b, cuda_type(w.in), n, n, n));
      CB(cublasLtMatrixLayoutCreate(&q.c, cuda_type(w.out), n, n, n));
      memset(q.alpha, 0, 8); memset(q.beta, 0, 8);
      switch (w.scale) { case F64: *(double*)q.alpha = w.alpha; break; case F32: *(float*)q.alpha = (float)w.alpha; break;
                         case F16: *(__half*)q.alpha = __double2half(w.alpha); break; case I32: *(int*)q.alpha = (int)w.alpha; break;
                         default: break; }
      if (w.gemmex) { q.ok = true; continue; }
      cublasLtMatmulPreference_t pref; CB(cublasLtMatmulPreferenceCreate(&pref));
      CB(cublasLtMatmulPreferenceSetAttribute(pref, CUBLASLT_MATMUL_PREF_MAX_WORKSPACE_BYTES, &wsz, sizeof wsz));
      cublasLtMatmulHeuristicResult_t h; int got = 0;
      cublasStatus_t s = cublasLtMatmulAlgoGetHeuristic(lt, q.op, q.a, q.b, q.c, q.c, pref, 1, &h, &got);
      cublasLtMatmulPreferenceDestroy(pref);
      if (s == CUBLAS_STATUS_SUCCESS && got > 0) { q.ok = true; q.algo = h.algo; }
      else printf("# %s n=%d: no algorithm (status %d)\n", w.name, n, (int)s);
    }
    auto run = [&](Plan& q) {
      const Variant& w = V[&q - P];
      if (w.gemmex) { cublasOperation_t ta = (nn_layout ? CUBLAS_OP_N : CUBLAS_OP_T);
        CB(cublasGemmEx(eh, ta, CUBLAS_OP_N, n, n, n, q.alpha, q.A, cuda_type(w.in), n, q.B, cuda_type(w.in), n, q.beta,
                        q.D, cuda_type(w.out), n, w.ct, CUBLAS_GEMM_DEFAULT)); return; }
      CB(cublasLtMatmul(lt, q.op, q.alpha, q.A, q.a, q.B, q.b, q.beta, q.D, q.c, q.D, q.c, &q.algo, ws, wsz, 0)); };
    std::vector<std::vector<double>> t(NV); int it[NV];
    for (int v = 0; v < NV; v++) if (P[v].ok) it[v] = calibrate([&] { run(P[v]); });
    for (int r = 0; r < rounds; r++)            // interleave the variants in every round
      for (int v = 0; v < NV; v++) if (P[v].ok) t[v].push_back(time_dev([&] { run(P[v]); }, it[v]));
    double* acc; CK(cudaMalloc(&acc, 16));
    for (int v = 0; v < NV; v++) {
      if (!P[v].ok) continue;
      run(P[v]); CK(cudaMemset(acc, 0, 16));
      bool isnn = nn_layout && V[v].in != E4M3 && V[v].in != I8 && V[v].in != FP4;
      err_acc<<<(unsigned)((nn + 255) / 256), 256>>>(P[v].D, V[v].out, isnn ? RN : R, nn, V[v].post, acc);
      double h2[2]; CK(cudaMemcpy(h2, acc, 16, cudaMemcpyDeviceToHost));
      Stats s = stats(t[v]); double fl = 2.0 * n * (double)n * n;
      printf("%s %d %.4f %.4f %.2f %.2f %.3e\n", V[v].name, n, s.min * 1e3, s.med * 1e3, fl / s.min * 1e-12, fl / s.med * 1e-12, sqrt(h2[0] / h2[1]));
      fflush(stdout);
    }
    for (int v = 0; v < NV; v++) { cudaFree(P[v].A); cudaFree(P[v].B); cudaFree(P[v].D); cudaFree(P[v].sa); cudaFree(P[v].sb);
      cublasLtMatmulDescDestroy(P[v].op); cublasLtMatrixLayoutDestroy(P[v].a); cublasLtMatrixLayoutDestroy(P[v].b); cublasLtMatrixLayoutDestroy(P[v].c); }
    cudaFree(acc); cudaFree(X); cudaFree(Y); cudaFree(R); cudaFree(RN);
  }
  return 0;
}
