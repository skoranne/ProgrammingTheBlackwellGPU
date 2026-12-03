// bw02_pipeline.cu : row sums of an R x C float matrix fed by TMA through a
// circular buffer of S stages with full / empty mbarriers.  Warp 0 is the
// producer (one elected lane issues the TMA loads), warps 1..4 consume.
// Persistent grid: G CTAs, CTA b handles row bands b, b+G, b+2G, ...
// Usage: bw02_pipeline [R] [C] [reps] [ctas_per_sm]   defaults 16384 8192 10 1
#include "bw02_common.h"
#include <vector>
#include <cmath>

constexpr int BR = 16;                       // box: 16 rows x BC floats (BC = 32, 64 or 256)
constexpr int NCW = 4;                        // consumer warps

template <int S, int BC>
__global__ void __launch_bounds__(32 * (NCW + 1))
rowsum_tma(const __grid_constant__ CUtensorMap m, float *__restrict__ out, int R, int C) {
  constexpr int TILE = BR * BC;
  extern __shared__ __align__(1024) unsigned char dyn[];
  float *buf = (float *)(((uintptr_t)dyn + 1023) & ~(uintptr_t)1023);
  __shared__ alignas(8) uint64_t full[S], empty[S];
  const int warp = threadIdx.x / 32, lane = threadIdx.x % 32;
  if (threadIdx.x == 0) {
    for (int s = 0; s < S; s++) { mbar_init(&full[s], 1); mbar_init(&empty[s], NCW); }
    mbar_fence_init();
  }
  __syncthreads();
  const int tpb = C / BC, nbands = R / BR;
  const int mybands = (nbands - (int)blockIdx.x + (int)gridDim.x - 1) / (int)gridDim.x;
  const long total = (long)mybands * tpb;
  if (warp == 0) {                                   // ---- producer
    if (lane == 0) {
      for (long i = 0; i < total; i++) {
        int s = i % S; uint32_t ph = (i / S) & 1;
        if (i >= S) mbar_wait(&empty[s], ph ^ 1);    // consumers freed this slot
        mbar_expect_tx(&full[s], TILE * 4);
        int band = blockIdx.x + (int)(i / tpb) * gridDim.x, t = i % tpb;
        tma_load_2d(buf + s * TILE, &m, t * BC, band * BR, &full[s]);
      }
    }
  } else {                                           // ---- consumers
    const int cw = warp - 1;
    float acc[BR / NCW] = {};
    for (long i = 0; i < total; i++) {
      int s = i % S; uint32_t ph = (i / S) & 1;
      mbar_wait(&full[s], ph);                       // TMA bytes have landed
      const float *b = buf + s * TILE;
#pragma unroll
      for (int rr = 0; rr < BR / NCW; rr++) {
        const float *row = b + (cw + NCW * rr) * BC;
        float a = 0.f;
#pragma unroll
        for (int k = 0; k < BC / 32; k++) a += row[lane + 32 * k];
        acc[rr] += a;
      }
      __syncwarp();
      if (lane == 0) mbar_arrive(&empty[s]);         // slot may be refilled
      if (i % tpb == tpb - 1) {                      // band finished: reduce and store
        int band = blockIdx.x + (int)(i / tpb) * gridDim.x;
#pragma unroll
        for (int rr = 0; rr < BR / NCW; rr++) {
          float v = acc[rr];
          for (int o = 16; o; o >>= 1) v += __shfl_xor_sync(0xffffffffu, v, o);
          if (lane == 0) out[band * BR + cw + NCW * rr] = v;
          acc[rr] = 0.f;
        }
      }
    }
  }
}

// plain loads, same persistent grid and same thread mapping (128 threads)
__global__ void __launch_bounds__(128)
rowsum_ld(const float *__restrict__ a, float *__restrict__ out, int R, int C) {
  const int warp = threadIdx.x / 32, lane = threadIdx.x % 32;
  for (int band = blockIdx.x; band < R / BR; band += gridDim.x)
    for (int rr = 0; rr < BR / NCW; rr++) {
      const float *row = a + (size_t)(band * BR + warp + NCW * rr) * C;
      float v = 0.f;
      for (int k = lane; k < C; k += 32) v += row[k];
      for (int o = 16; o; o >>= 1) v += __shfl_xor_sync(0xffffffffu, v, o);
      if (lane == 0) out[band * BR + warp + NCW * rr] = v;
    }
}

int main(int argc, char **argv) {
  int R = argc > 1 ? atoi(argv[1]) : 16384, C = argc > 2 ? atoi(argv[2]) : 8192;
  int reps = argc > 3 ? atoi(argv[3]) : 10, cps = argc > 4 ? atoi(argv[4]) : 1;
  if (R % BR || C % 256) { fprintf(stderr, "R %% 16, C %% 256 must be 0\n"); return 1; }
  CK(cudaFree(0));
  cudaDeviceProp p; CK(cudaGetDeviceProperties(&p, 0));
  int G = p.multiProcessorCount * cps;
  printf("device %s SMs %d  R=%d C=%d (%.0f MiB) grid=%d CTAs reps=%d\n", p.name,
         p.multiProcessorCount, R, C, (double)R * C * 4 / 1048576, G, reps);
  size_t n = (size_t)R * C;
  std::vector<float> h(n), ref(R), res(R);
  for (size_t i = 0; i < n; i++) h[i] = (float)((i * 7919u) % 17u) - 8.0f;  // small integers: exact sums
  for (int r = 0; r < R; r++) { double s = 0; for (int c = 0; c < C; c++) s += h[(size_t)r * C + c]; ref[r] = (float)s; }
  float *da, *dout;
  CK(cudaMalloc(&da, n * 4)); CK(cudaMalloc(&dout, R * 4));
  CK(cudaMemcpy(da, h.data(), n * 4, cudaMemcpyHostToDevice));
  CUtensorMap m32 = make_map_2d(da, R, C, BR, 32, CU_TENSOR_MAP_SWIZZLE_NONE);
  CUtensorMap m64 = make_map_2d(da, R, C, BR, 64, CU_TENSOR_MAP_SWIZZLE_NONE);
  CUtensorMap m256 = make_map_2d(da, R, C, BR, 256, CU_TENSOR_MAP_SWIZZLE_NONE);
  Timer tm;
  auto bench = [&](const char *name, auto launch) {
    CK(cudaMemset(dout, 0, R * 4));
    launch(); CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
    CK(cudaMemcpy(res.data(), dout, R * 4, cudaMemcpyDeviceToHost));
    int bad = 0; for (int r = 0; r < R; r++) if (res[r] != ref[r]) bad++;
    float best = 1e30f;
    for (int i = 0; i < reps; i++) { tm.start(); launch(); float ms = tm.stop(); best = fminf(best, ms); }
    CK(cudaGetLastError());
    printf("%-26s %8.3f ms %7.1f GB/s %s\n", name, best, n * 4.0 / (best * 1e6), bad ? "WRONG" : "ok");
  };
  auto tma = [&](auto kern, int S, int bc, const CUtensorMap &m) {
    size_t smem = (size_t)S * BR * bc * 4 + 1024;
    char name[64]; snprintf(name, 64, "rowsum_tma %2d KB S=%d", BR * bc * 4 / 1024, S);
    CK(cudaFuncSetAttribute(kern, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem));
    bench(name, [&] { kern<<<G, 32 * (NCW + 1), smem>>>(m, dout, R, C); });
  };
  bench("rowsum_ld (plain loads)", [&] { rowsum_ld<<<G, 128>>>(da, dout, R, C); });
  bench("rowsum_ld, grid = R/16", [&] { rowsum_ld<<<R / BR, 128>>>(da, dout, R, C); });
#define T32(S) tma(rowsum_tma<S, 32>, S, 32, m32);
#define T64(S) tma(rowsum_tma<S, 64>, S, 64, m64);
#define T256(S) tma(rowsum_tma<S, 256>, S, 256, m256);
  T32(1) T32(2) T32(3) T32(4) T32(6) T32(8) T32(12) T32(16)
  T64(1) T64(2) T64(3) T64(4) T64(6) T64(8)
  T256(1) T256(2) T256(3) T256(4)
  if (cps == 1) { T256(6) }
  CK(cudaFree(da)); CK(cudaFree(dout));
  return 0;
}
