// bw03_mma_bench.cu : warp-level mma.sync on the GB10 (sm_121a).
//
//  1. correctness: one warp, one mma per format, operands packed on the host
//     with the fragment layouts of the PTX ISA (CuTe MMA_Traits), result
//     compared with a double-precision host reference;
//  2. throughput: ILP independent accumulator chains per warp (ILP = 1 is a
//     dependent chain), many warps per SM, TFLOP/s per chip and per SM, and
//     the per-instruction latency of a dependent chain from clock64().
//
// Build: nvcc -O3 -std=c++17 -gencode arch=compute_121a,code=sm_121a -o bw03_mma_bench bw03_mma_bench.cu
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cmath>
#include <vector>
#include <cuda_runtime.h>
#include <cuda_fp16.h>
#include <cuda_bf16.h>
#include <cuda_fp8.h>

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { \
  fprintf(stderr, "CUDA error %s at %s:%d\n", cudaGetErrorString(e_), __FILE__, __LINE__); \
  exit(1); } } while (0)

// ---------------------------------------------------------------- variants
// Every variant: A in 4 x b32, B in 2 x b32, accumulator 4 x f32 / s32 or
// 2 x f16x2.  SFA/SFB are the per-lane scale registers of the block-scaled
// kinds (ignored by the others).
struct AccF { float c[4]; };
struct AccH { uint32_t c[2]; };
struct AccI { int c[4]; };

#define MMA4F(INSTR) \
  asm volatile(INSTR " {%0,%1,%2,%3}, {%4,%5,%6,%7}, {%8,%9}, {%0,%1,%2,%3};" \
    : "+f"(d.c[0]), "+f"(d.c[1]), "+f"(d.c[2]), "+f"(d.c[3]) \
    : "r"(a[0]), "r"(a[1]), "r"(a[2]), "r"(a[3]), "r"(b[0]), "r"(b[1]))

struct V_F16 { using Acc = AccF; static constexpr int M=16,N=8,K=16; static constexpr const char* name="f16.f32 m16n8k16";
  __device__ static void step(Acc& d, const uint32_t* a, const uint32_t* b, uint32_t, uint32_t) {
    MMA4F("mma.sync.aligned.m16n8k16.row.col.f32.f16.f16.f32"); } };
struct V_BF16 { using Acc = AccF; static constexpr int M=16,N=8,K=16; static constexpr const char* name="bf16.f32 m16n8k16";
  __device__ static void step(Acc& d, const uint32_t* a, const uint32_t* b, uint32_t, uint32_t) {
    MMA4F("mma.sync.aligned.m16n8k16.row.col.f32.bf16.bf16.f32"); } };
struct V_TF32 { using Acc = AccF; static constexpr int M=16,N=8,K=8; static constexpr const char* name="tf32.f32 m16n8k8";
  __device__ static void step(Acc& d, const uint32_t* a, const uint32_t* b, uint32_t, uint32_t) {
    MMA4F("mma.sync.aligned.m16n8k8.row.col.f32.tf32.tf32.f32"); } };
struct V_E4M3 { using Acc = AccF; static constexpr int M=16,N=8,K=32; static constexpr const char* name="e4m3.f32 m16n8k32";
  __device__ static void step(Acc& d, const uint32_t* a, const uint32_t* b, uint32_t, uint32_t) {
    MMA4F("mma.sync.aligned.m16n8k32.row.col.f32.e4m3.e4m3.f32"); } };
struct V_E2M1 { using Acc = AccF; static constexpr int M=16,N=8,K=32; static constexpr const char* name="f8f6f4 e2m1.f32 m16n8k32";
  __device__ static void step(Acc& d, const uint32_t* a, const uint32_t* b, uint32_t, uint32_t) {
    MMA4F("mma.sync.aligned.kind::f8f6f4.m16n8k32.row.col.f32.e2m1.e2m1.f32"); } };
struct V_F16H { using Acc = AccH; static constexpr int M=16,N=8,K=16; static constexpr const char* name="f16.f16 m16n8k16";
  __device__ static void step(Acc& d, const uint32_t* a, const uint32_t* b, uint32_t, uint32_t) {
    asm volatile("mma.sync.aligned.m16n8k16.row.col.f16.f16.f16.f16 {%0,%1}, {%2,%3,%4,%5}, {%6,%7}, {%0,%1};"
      : "+r"(d.c[0]), "+r"(d.c[1]) : "r"(a[0]), "r"(a[1]), "r"(a[2]), "r"(a[3]), "r"(b[0]), "r"(b[1])); } };
struct V_E4M3H { using Acc = AccH; static constexpr int M=16,N=8,K=32; static constexpr const char* name="e4m3.f16 m16n8k32";
  __device__ static void step(Acc& d, const uint32_t* a, const uint32_t* b, uint32_t, uint32_t) {
    asm volatile("mma.sync.aligned.m16n8k32.row.col.f16.e4m3.e4m3.f16 {%0,%1}, {%2,%3,%4,%5}, {%6,%7}, {%0,%1};"
      : "+r"(d.c[0]), "+r"(d.c[1]) : "r"(a[0]), "r"(a[1]), "r"(a[2]), "r"(a[3]), "r"(b[0]), "r"(b[1])); } };
struct V_S8 { using Acc = AccI; static constexpr int M=16,N=8,K=32; static constexpr const char* name="s8.s32 m16n8k32";
  __device__ static void step(Acc& d, const uint32_t* a, const uint32_t* b, uint32_t, uint32_t) {
    asm volatile("mma.sync.aligned.m16n8k32.row.col.s32.s8.s8.s32 {%0,%1,%2,%3}, {%4,%5,%6,%7}, {%8,%9}, {%0,%1,%2,%3};"
      : "+r"(d.c[0]), "+r"(d.c[1]), "+r"(d.c[2]), "+r"(d.c[3])
      : "r"(a[0]), "r"(a[1]), "r"(a[2]), "r"(a[3]), "r"(b[0]), "r"(b[1])); } };
// MXFP8-style block scaling, FP4 elements in 8-bit containers, one UE8M0 scale per 32 K
struct V_MXF8F6F4 { using Acc = AccF; static constexpr int M=16,N=8,K=32; static constexpr const char* name="mxf8f6f4 e2m1 x ue8m0 m16n8k32";
  __device__ static void step(Acc& d, const uint32_t* a, const uint32_t* b, uint32_t sa, uint32_t sb) {
    asm volatile("mma.sync.aligned.kind::mxf8f6f4.block_scale.scale_vec::1X.m16n8k32.row.col.f32.e2m1.e2m1.f32.ue8m0 "
      "{%0,%1,%2,%3}, {%4,%5,%6,%7}, {%8,%9}, {%0,%1,%2,%3}, {%10}, {%11,%12}, {%13}, {%14,%15};"
      : "+f"(d.c[0]), "+f"(d.c[1]), "+f"(d.c[2]), "+f"(d.c[3])
      : "r"(a[0]), "r"(a[1]), "r"(a[2]), "r"(a[3]), "r"(b[0]), "r"(b[1]),
        "r"(sa), "h"((uint16_t)0), "h"((uint16_t)0), "r"(sb), "h"((uint16_t)0), "h"((uint16_t)0)); } };
// NVFP4: packed E2M1, one UE4M3 scale per 16 K (scale_vec::4X over K = 64)
struct V_NVFP4 { using Acc = AccF; static constexpr int M=16,N=8,K=64; static constexpr const char* name="mxf4nvf4 e2m1 x ue4m3 m16n8k64";
  __device__ static void step(Acc& d, const uint32_t* a, const uint32_t* b, uint32_t sa, uint32_t sb) {
    asm volatile("mma.sync.aligned.kind::mxf4nvf4.block_scale.scale_vec::4X.m16n8k64.row.col.f32.e2m1.e2m1.f32.ue4m3 "
      "{%0,%1,%2,%3}, {%4,%5,%6,%7}, {%8,%9}, {%0,%1,%2,%3}, {%10}, {%11,%12}, {%13}, {%14,%15};"
      : "+f"(d.c[0]), "+f"(d.c[1]), "+f"(d.c[2]), "+f"(d.c[3])
      : "r"(a[0]), "r"(a[1]), "r"(a[2]), "r"(a[3]), "r"(b[0]), "r"(b[1]),
        "r"(sa), "h"((uint16_t)0), "h"((uint16_t)0), "r"(sb), "h"((uint16_t)0), "h"((uint16_t)0)); } };
// MXFP4: packed E2M1, one UE8M0 scale per 32 K (scale_vec::2X over K = 64)
struct V_MXFP4 { using Acc = AccF; static constexpr int M=16,N=8,K=64; static constexpr const char* name="mxf4nvf4 e2m1 x ue8m0 m16n8k64 (2X)";
  __device__ static void step(Acc& d, const uint32_t* a, const uint32_t* b, uint32_t sa, uint32_t sb) {
    asm volatile("mma.sync.aligned.kind::mxf4nvf4.block_scale.scale_vec::2X.m16n8k64.row.col.f32.e2m1.e2m1.f32.ue8m0 "
      "{%0,%1,%2,%3}, {%4,%5,%6,%7}, {%8,%9}, {%0,%1,%2,%3}, {%10}, {%11,%12}, {%13}, {%14,%15};"
      : "+f"(d.c[0]), "+f"(d.c[1]), "+f"(d.c[2]), "+f"(d.c[3])
      : "r"(a[0]), "r"(a[1]), "r"(a[2]), "r"(a[3]), "r"(b[0]), "r"(b[1]),
        "r"(sa), "h"((uint16_t)0), "h"((uint16_t)0), "r"(sb), "h"((uint16_t)0), "h"((uint16_t)0)); } };

template <class Acc> __device__ float accsum(const Acc& d);
template <> __device__ float accsum<AccF>(const AccF& d) { return d.c[0]+d.c[1]+d.c[2]+d.c[3]; }
template <> __device__ float accsum<AccI>(const AccI& d) { return (float)(d.c[0]+d.c[1]+d.c[2]+d.c[3]); }
template <> __device__ float accsum<AccH>(const AccH& d) { return __uint_as_float(d.c[0] ^ d.c[1]); }

// ---------------------------------------------------------------- kernels
// one warp: 4 A regs, 2 B regs, 1 SFA, 1 SFB per lane in; 4 D words per lane out
template <class V>
__global__ void k_one(const uint32_t* ain, const uint32_t* bin, const uint32_t* sain,
                      const uint32_t* sbin, uint32_t* dout) {
  int l = threadIdx.x;
  uint32_t a[4], b[2];
  for (int r = 0; r < 4; ++r) a[r] = ain[l * 4 + r];
  for (int r = 0; r < 2; ++r) b[r] = bin[l * 2 + r];
  typename V::Acc d; memset(&d, 0, sizeof(d));
  V::step(d, a, b, sain[l], sbin[l]);
  const uint32_t* w = reinterpret_cast<const uint32_t*>(&d);
  for (int r = 0; r < (int)(sizeof(d) / 4); ++r) dout[l * 4 + r] = w[r];
}

template <class V, int ILP>
__global__ void k_tput(float* out, long long* cyc, int iters, uint32_t seed, uint32_t sa, uint32_t sb) {
  uint32_t a[4], b[2];
  uint32_t x = seed ^ (threadIdx.x * 2654435761u);
  // small operand bit patterns (exponent field kept low) so nothing overflows quickly
  for (int r = 0; r < 4; ++r) { x = x * 1664525u + 1013904223u; a[r] = x & 0x11111111u; }
  for (int r = 0; r < 2; ++r) { x = x * 1664525u + 1013904223u; b[r] = x & 0x01010101u; }
  typename V::Acc d[ILP];
  memset(d, 0, sizeof(d));
  long long t0 = clock64();
  for (int i = 0; i < iters; ++i) {
#pragma unroll
    for (int j = 0; j < ILP; ++j) V::step(d[j], a, b, sa, sb);
  }
  long long t1 = clock64();
  float s = 0.f;
#pragma unroll
  for (int j = 0; j < ILP; ++j) s += accsum(d[j]);
  out[blockIdx.x * blockDim.x + threadIdx.x] = s;
  if (threadIdx.x == 0) cyc[blockIdx.x] = t1 - t0;
}

// ---------------------------------------------------------------- host formats
static inline float u2f(uint32_t u) { float f; memcpy(&f, &u, 4); return f; }
static const float kE2M1[16] = {0.f, .5f, 1.f, 1.5f, 2.f, 3.f, 4.f, 6.f,
                                -0.f, -.5f, -1.f, -1.5f, -2.f, -3.f, -4.f, -6.f};
static float ue4m3_val(uint8_t c) {        // unsigned E4M3, bias 7
  int e = (c >> 3) & 15, m = c & 7;
  return e ? ldexpf(1.f + m / 8.f, e - 7) : ldexpf(m / 8.f, -6);
}
static float ue8m0_val(uint8_t c) { return ldexpf(1.f, (int)c - 127); }

enum Fmt { F16, BF16, TF32, E4M3, E2M1C, S8, MXF8F6F4, NVFP4, MXFP4 };

// fill A (16 x K, row-major values) and B (K x 8, b[k*8+n]) with exactly
// representable values, encode, pack per lane, run, compare
template <class V>
static bool check(Fmt f, FILE* log) {
  const int M = 16, N = 8, K = V::K;
  std::vector<double> A(M * K), B(K * N), SA(M * 4, 1.0), SB(N * 4, 1.0);
  std::vector<uint32_t> ha(32 * 4, 0), hb(32 * 2, 0), hsa(32, 0), hsb(32, 0), hd(32 * 4, 0);
  srand(12345 + (int)f);
  std::vector<uint32_t> codeA(M * K), codeB(K * N);
  for (int i = 0; i < M * K; ++i) {
    int r = rand();
    switch (f) {
      case F16: case BF16: { float v = ((r % 17) - 8) * 0.25f; A[i] = v;
        codeA[i] = (f == F16) ? __half_as_ushort(__float2half(v)) : __bfloat16_as_ushort(__float2bfloat16(v)); break; }
      case TF32: { float v = ((r % 33) - 16) * 0.125f; A[i] = v; memcpy(&codeA[i], &v, 4); break; }
      case E4M3: { float v = ((r % 17) - 8) * 0.5f; A[i] = v;
        codeA[i] = __nv_cvt_float_to_fp8(v, __NV_SATFINITE, __NV_E4M3); break; }
      case S8: { int v = (r % 41) - 20; A[i] = v; codeA[i] = (uint8_t)(int8_t)v; break; }
      default: { int c = r & 15; A[i] = kE2M1[c]; codeA[i] = c; break; }
    }
  }
  for (int i = 0; i < K * N; ++i) {
    int r = rand();
    switch (f) {
      case F16: case BF16: { float v = ((r % 13) - 6) * 0.5f; B[i] = v;
        codeB[i] = (f == F16) ? __half_as_ushort(__float2half(v)) : __bfloat16_as_ushort(__float2bfloat16(v)); break; }
      case TF32: { float v = ((r % 17) - 8) * 0.25f; B[i] = v; memcpy(&codeB[i], &v, 4); break; }
      case E4M3: { float v = ((r % 13) - 6) * 0.25f; B[i] = v;
        codeB[i] = __nv_cvt_float_to_fp8(v, __NV_SATFINITE, __NV_E4M3); break; }
      case S8: { int v = (r % 31) - 15; B[i] = v; codeB[i] = (uint8_t)(int8_t)v; break; }
      default: { int c = r & 15; B[i] = kE2M1[c]; codeB[i] = c; break; }
    }
  }
  // scales: per row of A / column of B and per K block
  int nblk = (f == NVFP4) ? 4 : (f == MXFP4) ? 2 : (f == MXF8F6F4) ? 1 : 0;
  std::vector<uint8_t> scA(M * 4, 0), scB(N * 4, 0);
  if (nblk) {
    static const uint8_t u43[4] = {0x38, 0x3C, 0x30, 0x41};   // 1.0 1.5 0.5 2.25
    for (int m = 0; m < M; ++m) for (int j = 0; j < nblk; ++j) {
      uint8_t c = (f == NVFP4) ? u43[(m + 3 * j) & 3] : (uint8_t)(126 + ((m + j) % 4));
      scA[m * 4 + j] = c; SA[m * 4 + j] = (f == NVFP4) ? ue4m3_val(c) : ue8m0_val(c); }
    for (int n = 0; n < N; ++n) for (int j = 0; j < nblk; ++j) {
      uint8_t c = (f == NVFP4) ? u43[(n + j + 1) & 3] : (uint8_t)(127 + ((n + 2 * j) % 3) - 1);
      scB[n * 4 + j] = c; SB[n * 4 + j] = (f == NVFP4) ? ue4m3_val(c) : ue8m0_val(c); }
  }
  // pack per lane: g = lane>>2 (row of A / column of B), t = lane&3
  for (int l = 0; l < 32; ++l) {
    int g = l >> 2, t = l & 3;
    for (int r = 0; r < 4; ++r) {
      int row = g + 8 * (r & 1); uint32_t w = 0;
      if (f == F16 || f == BF16) {            // 2 x 16-bit: k = 2t + 8*(r>>1) + {0,1}
        int k = 2 * t + 8 * (r >> 1);
        w = codeA[row * K + k] | (codeA[row * K + k + 1] << 16);
      } else if (f == TF32) {                 // 1 x 32-bit: a0 (g,t) a1 (g+8,t) a2 (g,t+4) a3 (g+8,t+4)
        w = codeA[row * K + t + 4 * (r >> 1)];
      } else if (f == NVFP4 || f == MXFP4) {  // 8 x 4-bit: k = 8t + 32*(r>>1) + i
        int k = 8 * t + 32 * (r >> 1);
        for (int i = 0; i < 8; ++i) w |= codeA[row * K + k + i] << (4 * i);
      } else {                                // 4 x 8-bit: k = 4t + 16*(r>>1) + i
        int k = 4 * t + 16 * (r >> 1);
        for (int i = 0; i < 4; ++i) {
          uint32_t c = codeA[row * K + k + i];
          if (f == E2M1C || f == MXF8F6F4) c <<= 2;   // FP4 sits in bits 5..2 of its byte
          w |= c << (8 * i); }
      }
      ha[l * 4 + r] = w;
    }
    for (int r = 0; r < 2; ++r) {
      uint32_t w = 0;
      if (f == F16 || f == BF16) { int k = 2 * t + 8 * r; w = codeB[k * N + g] | (codeB[(k + 1) * N + g] << 16); }
      else if (f == TF32) { w = codeB[(t + 4 * r) * N + g]; }
      else if (f == NVFP4 || f == MXFP4) { int k = 8 * t + 32 * r;
        for (int i = 0; i < 8; ++i) w |= codeB[(k + i) * N + g] << (4 * i); }
      else { int k = 4 * t + 16 * r;
        for (int i = 0; i < 4; ++i) { uint32_t c = codeB[(k + i) * N + g];
          if (f == E2M1C || f == MXF8F6F4) c <<= 2; w |= c << (8 * i); } }
      hb[l * 2 + r] = w;
    }
    // scale registers (CuTe SFALayout/SFBLayout): A row g + 8*(lane&1), B column g; byte j = K block j
    int arow = g + 8 * (l & 1);
    for (int j = 0; j < 4; ++j) { hsa[l] |= (uint32_t)scA[arow * 4 + j] << (8 * j);
                                  hsb[l] |= (uint32_t)scB[g * 4 + j] << (8 * j); }
  }
  uint32_t *da, *db, *dsa, *dsb, *dd;
  CK(cudaMalloc(&da, 512)); CK(cudaMalloc(&db, 256)); CK(cudaMalloc(&dsa, 128));
  CK(cudaMalloc(&dsb, 128)); CK(cudaMalloc(&dd, 512));
  CK(cudaMemcpy(da, ha.data(), 512, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(db, hb.data(), 256, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(dsa, hsa.data(), 128, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(dsb, hsb.data(), 128, cudaMemcpyHostToDevice));
  CK(cudaMemset(dd, 0, 512));
  k_one<V><<<1, 32>>>(da, db, dsa, dsb, dd);
  CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
  CK(cudaMemcpy(hd.data(), dd, 512, cudaMemcpyDeviceToHost));
  cudaFree(da); cudaFree(db); cudaFree(dsa); cudaFree(dsb); cudaFree(dd);
  // reference and comparison; D: reg r -> row g + 8*(r>>1), col 2t + (r&1)
  double maxerr = 0, maxref = 0;
  int bs = nblk ? K / nblk : K;
  for (int l = 0; l < 32; ++l) {
    int g = l >> 2, t = l & 3;
    for (int r = 0; r < 4; ++r) {
      int row = g + 8 * (r >> 1), col = 2 * t + (r & 1);
      double ref = 0;
      for (int k = 0; k < K; ++k) {
        double s = nblk ? SA[row * 4 + k / bs] * SB[col * 4 + k / bs] : 1.0;
        ref += A[row * K + k] * B[k * N + col] * s;
      }
      double got;
      if (f == S8) got = (double)(int)hd[l * 4 + r];
      else got = (double)u2f(hd[l * 4 + r]);
      maxerr = fmax(maxerr, fabs(got - ref)); maxref = fmax(maxref, fabs(ref));
    }
  }
  bool ok = maxerr <= 1e-6 * fmax(1.0, maxref);
  fprintf(log, "check %-36s max|ref| %9.4f  max|err| %.3g  %s\n", V::name, maxref, maxerr, ok ? "PASS" : "FAIL");
  return ok;
}

template <class V, int ILP>
static void bench(int nsm, double ghz_nominal, FILE* log, int blocks_per_sm, int warps, int iters, int reps,
                  uint32_t sa, uint32_t sb) {
  int blocks = nsm * blocks_per_sm, threads = 32 * warps;
  float* out; long long* cyc;
  CK(cudaMalloc(&out, sizeof(float) * blocks * threads));
  CK(cudaMalloc(&cyc, sizeof(long long) * blocks));
  cudaEvent_t e0, e1; CK(cudaEventCreate(&e0)); CK(cudaEventCreate(&e1));
  k_tput<V, ILP><<<blocks, threads>>>(out, cyc, 16, 1u, sa, sb);   // warm-up
  CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
  float best = 1e30f; long long bestcyc = 0;
  for (int r = 0; r < reps; ++r) {
    CK(cudaEventRecord(e0));
    k_tput<V, ILP><<<blocks, threads>>>(out, cyc, iters, 1u + r, sa, sb);
    CK(cudaEventRecord(e1)); CK(cudaGetLastError()); CK(cudaEventSynchronize(e1));
    float ms; CK(cudaEventElapsedTime(&ms, e0, e1));
    if (ms < best) {
      best = ms;
      std::vector<long long> hc(blocks);
      CK(cudaMemcpy(hc.data(), cyc, sizeof(long long) * blocks, cudaMemcpyDeviceToHost));
      long long mx = 0; for (auto c : hc) mx = c > mx ? c : mx; bestcyc = mx;
    }
  }
  double flop = 2.0 * V::M * V::N * V::K * (double)iters * ILP * warps * blocks;
  double tflops = flop / (best * 1e-3) / 1e12;
  double cyc_per_mma = (double)bestcyc / ((double)iters * ILP);      // per warp, issue to issue
  double flop_per_clk_sm = flop / nsm / ((double)bestcyc);           // from the SM clock counter
  double eff_ghz = (double)bestcyc / (best * 1e-3) / 1e9;
  fprintf(log, "tput %-36s ILP %d  blk/SM %d warps %d  %8.3f ms  %8.2f TFLOP/s  %7.3f TFLOP/s/SM  "
               "%6.2f clk/mma/warp  %6.0f FLOP/clk/SM  clk %.3f GHz\n",
          V::name, ILP, blocks_per_sm, warps, best, tflops, tflops / nsm, cyc_per_mma, flop_per_clk_sm, eff_ghz);
  fflush(log);
  cudaFree(out); cudaFree(cyc); cudaEventDestroy(e0); cudaEventDestroy(e1);
}

template <class V>
static void suite(int nsm, FILE* log, int iters, uint32_t sa, uint32_t sb) {
  bench<V, 1>(nsm, 0, log, 1, 1, iters, 3, sa, sb);      // latency: one warp per SM, dependent chain
  bench<V, 1>(nsm, 0, log, 4, 4, iters, 5, sa, sb);      // dependent chains, 16 warps per SM
  bench<V, 4>(nsm, 0, log, 2, 4, iters, 5, sa, sb);      // 4 independent chains, 8 warps per SM
  bench<V, 8>(nsm, 0, log, 4, 4, iters, 5, sa, sb);      // 8 independent chains, 16 warps per SM
}

int main(int argc, char** argv) {
  int iters = argc > 1 ? atoi(argv[1]) : 4096;
  bool only_check = argc > 2 && !strcmp(argv[2], "check");
  bool sweep = argc > 2 && !strcmp(argv[2], "sweep");
  cudaDeviceProp p; CK(cudaGetDeviceProperties(&p, 0));
  int clk_khz = 0; CK(cudaDeviceGetAttribute(&clk_khz, cudaDevAttrClockRate, 0));
  printf("device %s  cc %d.%d  SMs %d  clockRate attr %.3f GHz  iters %d\n",
         p.name, p.major, p.minor, p.multiProcessorCount, clk_khz / 1e6, iters);
  bool ok = true;
  ok &= check<V_F16>(F16, stdout);
  ok &= check<V_BF16>(BF16, stdout);
  ok &= check<V_TF32>(TF32, stdout);
  ok &= check<V_E4M3>(E4M3, stdout);
  ok &= check<V_S8>(S8, stdout);
  ok &= check<V_E2M1>(E2M1C, stdout);
  ok &= check<V_MXF8F6F4>(MXF8F6F4, stdout);
  ok &= check<V_MXFP4>(MXFP4, stdout);
  ok &= check<V_NVFP4>(NVFP4, stdout);
  printf("all checks %s\n", ok ? "PASS" : "FAIL");
  if (only_check) return ok ? 0 : 1;
  int nsm = p.multiProcessorCount;
  const uint32_t one43 = 0x38383838u, one80 = 0x7F7F7F7Fu;
  if (sweep) {   // warps per SM 1..32 (one block per SM), dependent chain and 2 chains
    for (int w : {1, 2, 3, 4, 6, 8, 12, 16, 24, 32}) {
      bench<V_F16, 1>(nsm, 0, stdout, 1, w, iters, 5, 0, 0);
      bench<V_F16, 2>(nsm, 0, stdout, 1, w, iters, 5, 0, 0);
      bench<V_E4M3, 1>(nsm, 0, stdout, 1, w, iters, 5, 0, 0);
      bench<V_NVFP4, 1>(nsm, 0, stdout, 1, w, iters, 5, one43, one43);
      bench<V_NVFP4, 2>(nsm, 0, stdout, 1, w, iters, 5, one43, one43);
    }
    return ok ? 0 : 1;
  }
  suite<V_F16>(nsm, stdout, iters, 0, 0);
  suite<V_F16H>(nsm, stdout, iters, 0, 0);
  suite<V_BF16>(nsm, stdout, iters, 0, 0);
  suite<V_TF32>(nsm, stdout, iters, 0, 0);
  suite<V_E4M3>(nsm, stdout, iters, 0, 0);
  suite<V_E4M3H>(nsm, stdout, iters, 0, 0);
  suite<V_S8>(nsm, stdout, iters, 0, 0);
  suite<V_E2M1>(nsm, stdout, iters, 0, 0);
  suite<V_MXF8F6F4>(nsm, stdout, iters, one80, one80);
  suite<V_MXFP4>(nsm, stdout, iters, one80, one80);
  suite<V_NVFP4>(nsm, stdout, iters, one43, one43);
  return ok ? 0 : 1;
}
