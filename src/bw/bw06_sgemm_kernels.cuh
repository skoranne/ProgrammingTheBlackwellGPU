// bw06_sgemm_kernels.cuh : FP32 GEMM on the CUDA cores, C = A*B, all row-major,
// n x n, n a multiple of 128.  Steps 0-4 of the GB10 progression.
#pragma once
#include "bw06_common.cuh"

// ---- step 0: one thread per element of C (the naive kernel of src/bench/matmul.cpp)
__global__ void sg0_naive(const float *A, const float *B, float *C, int n) {
  int j = blockIdx.x * blockDim.x + threadIdx.x;
  int i = blockIdx.y * blockDim.y + threadIdx.y;
  if (i >= n || j >= n) return;
  float s = 0;
  for (int k = 0; k < n; k++) s += A[(size_t)i * n + k] * B[(size_t)k * n + j];
  C[(size_t)i * n + j] = s;
}

// ---- step 0b: 16x16 tiles in shared memory (mm_tiled of src/bench/matmul.cpp)
#define TS 16
__global__ void sg0_tiled(const float *A, const float *B, float *C, int n) {
  __shared__ float sa[TS][TS], sb[TS][TS];
  int tx = threadIdx.x, ty = threadIdx.y;
  int j = blockIdx.x * TS + tx, i = blockIdx.y * TS + ty;
  float s = 0;
  for (int t = 0; t < n / TS; t++) {
    sa[ty][tx] = A[(size_t)i * n + t * TS + tx];
    sb[ty][tx] = B[(size_t)(t * TS + ty) * n + j];
    __syncthreads();
    for (int k = 0; k < TS; k++) s += sa[ty][k] * sb[k][tx];
    __syncthreads();
  }
  C[(size_t)i * n + j] = s;
}

// ---- step 1: register blocking.  64x64 block tile, BK = 16, 256 threads,
// each thread owns a 4x4 micro-tile of C held in registers (rows ty+16i,
// columns tx+16j), so every value read from shared memory is used 4 times.
__global__ void __launch_bounds__(256) sg1_regblock(const float *A, const float *B,
                                                   float *C, int n) {
  constexpr int BM = 64, BN = 64, BK = 16;
  __shared__ float As[BM][BK + 1];
  __shared__ float Bs[BK][BN];
  const int tid = threadIdx.x, tx = tid % 16, ty = tid / 16;
  const int row0 = blockIdx.y * BM, col0 = blockIdx.x * BN;
  float acc[4][4] = {};
  for (int k0 = 0; k0 < n; k0 += BK) {
    for (int i = 0; i < 4; i++) {  // 1024 elements of A and of B, 4 per thread
      int idx = tid + i * 256;
      As[idx / BK][idx % BK] = A[(size_t)(row0 + idx / BK) * n + k0 + idx % BK];
      Bs[idx / BN][idx % BN] = B[(size_t)(k0 + idx / BN) * n + col0 + idx % BN];
    }
    __syncthreads();
#pragma unroll
    for (int kk = 0; kk < BK; kk++) {
      float a[4], b[4];
#pragma unroll
      for (int i = 0; i < 4; i++) a[i] = As[ty + 16 * i][kk];
#pragma unroll
      for (int j = 0; j < 4; j++) b[j] = Bs[kk][tx + 16 * j];
#pragma unroll
      for (int i = 0; i < 4; i++)
#pragma unroll
        for (int j = 0; j < 4; j++) acc[i][j] += a[i] * b[j];
    }
    __syncthreads();
  }
  for (int i = 0; i < 4; i++)
    for (int j = 0; j < 4; j++)
      C[(size_t)(row0 + ty + 16 * i) * n + col0 + tx + 16 * j] = acc[i][j];
}

// ---- step 2: 128x128 block tile, BK = 8, 256 threads, 8x8 micro-tile per
// thread; float4 global loads, A stored transposed in shared memory (As[k][m])
// so that both operands are read as float4; float4 stores of C.
constexpr int S2_BM = 128, S2_BN = 128, S2_BK = 8, S2_PAD = 4;
__device__ __forceinline__ void s2_compute(const float (*As)[S2_BM + S2_PAD],
                                           const float (*Bs)[S2_BN], int tx, int ty,
                                           float acc[8][8]) {
#pragma unroll
  for (int kk = 0; kk < S2_BK; kk++) {
    float a[8], b[8];
    *(float4 *)&a[0] = *(const float4 *)&As[kk][ty * 4];
    *(float4 *)&a[4] = *(const float4 *)&As[kk][64 + ty * 4];
    *(float4 *)&b[0] = *(const float4 *)&Bs[kk][tx * 4];
    *(float4 *)&b[4] = *(const float4 *)&Bs[kk][64 + tx * 4];
#pragma unroll
    for (int i = 0; i < 8; i++)
#pragma unroll
      for (int j = 0; j < 8; j++) acc[i][j] += a[i] * b[j];
  }
}
__device__ __forceinline__ void s2_store(float *C, int n, int row0, int col0, int tx,
                                         int ty, float acc[8][8]) {
#pragma unroll
  for (int i = 0; i < 8; i++) {
    int r = row0 + (i < 4 ? ty * 4 + i : 64 + ty * 4 + i - 4);
    *(float4 *)&C[(size_t)r * n + col0 + tx * 4] =
        make_float4(acc[i][0], acc[i][1], acc[i][2], acc[i][3]);
    *(float4 *)&C[(size_t)r * n + col0 + 64 + tx * 4] =
        make_float4(acc[i][4], acc[i][5], acc[i][6], acc[i][7]);
  }
}
__global__ void __launch_bounds__(256) sg2_vec(const float *A, const float *B, float *C,
                                              int n) {
  __shared__ __align__(16) float As[S2_BK][S2_BM + S2_PAD];
  __shared__ __align__(16) float Bs[S2_BK][S2_BN];
  const int tid = threadIdx.x, tx = tid % 16, ty = tid / 16;
  const int row0 = blockIdx.y * S2_BM, col0 = blockIdx.x * S2_BN;
  const int ar = tid / 2, ac = (tid % 2) * 4;    // A: 128 rows x 2 float4
  const int br = tid / 32, bc = (tid % 32) * 4;  // B: 8 rows x 32 float4
  float acc[8][8] = {};
  for (int k0 = 0; k0 < n; k0 += S2_BK) {
    float4 va = *(const float4 *)&A[(size_t)(row0 + ar) * n + k0 + ac];
    float4 vb = *(const float4 *)&B[(size_t)(k0 + br) * n + col0 + bc];
    As[ac + 0][ar] = va.x; As[ac + 1][ar] = va.y;
    As[ac + 2][ar] = va.z; As[ac + 3][ar] = va.w;
    *(float4 *)&Bs[br][bc] = vb;
    __syncthreads();
    s2_compute(As, Bs, tx, ty, acc);
    __syncthreads();
  }
  s2_store(C, n, row0, col0, tx, ty, acc);
}

// ---- step 3: step 2 plus a 3-stage cp.async pipeline (Ampere-style
// asynchronous copies global -> shared that bypass the registers).
__device__ __forceinline__ void cp_async4(void *s, const void *g) {
  uint32_t sa = (uint32_t)__cvta_generic_to_shared(s);
  asm volatile("cp.async.ca.shared.global [%0], [%1], 4;" ::"r"(sa), "l"(g));
}
__device__ __forceinline__ void cp_async16(void *s, const void *g) {
  uint32_t sa = (uint32_t)__cvta_generic_to_shared(s);
  asm volatile("cp.async.cg.shared.global [%0], [%1], 16;" ::"r"(sa), "l"(g));
}
__device__ __forceinline__ void cp_commit() { asm volatile("cp.async.commit_group;"); }
template <int N> __device__ __forceinline__ void cp_wait() {
  asm volatile("cp.async.wait_group %0;" ::"n"(N));
}
constexpr int S3_ST = 3;
template <bool SWZ = false>
__global__ void __launch_bounds__(256) sg3_cpasync(const float *A, const float *B,
                                                  float *C, int n) {
  __shared__ __align__(16) float As[S3_ST][S2_BK][S2_BM + S2_PAD];
  __shared__ __align__(16) float Bs[S3_ST][S2_BK][S2_BN];
  const int tid = threadIdx.x, tx = tid % 16, ty = tid / 16;
  int bm, bn;
  tile_coords<SWZ>(bm, bn);
  const int row0 = bm * S2_BM, col0 = bn * S2_BN;
  const int ar = tid / 2, ac = (tid % 2) * 4, br = tid / 32, bc = (tid % 32) * 4;
  auto load = [&](int st, int k0) {
    const float *ga = &A[(size_t)(row0 + ar) * n + k0 + ac];
    for (int j = 0; j < 4; j++) cp_async4(&As[st][ac + j][ar], ga + j);  // transpose
    cp_async16(&Bs[st][br][bc], &B[(size_t)(k0 + br) * n + col0 + bc]);
  };
  const int KT = n / S2_BK;
  for (int s = 0; s < S3_ST - 1; s++) {  // prologue: fill S-1 stages
    if (s < KT) load(s, s * S2_BK);
    cp_commit();
  }
  float acc[8][8] = {};
  for (int kt = 0; kt < KT; kt++) {
    cp_wait<S3_ST - 2>();  // tile kt has landed (for this thread)
    __syncthreads();       // ... and for every thread; stage (kt-1)%S is free
    int nk = kt + S3_ST - 1;
    if (nk < KT) load(nk % S3_ST, nk * S2_BK);
    cp_commit();
    s2_compute(As[kt % S3_ST], Bs[kt % S3_ST], tx, ty, acc);
  }
  s2_store(C, n, row0, col0, tx, ty, acc);
}
