// bw02_dsmem.cu : distributed shared memory with explicit PTX addressing.
//  bandwidth: ld.shared.v4 (local) vs ld.shared::cluster.v4 on an address made by
//             mapa for (a) the own rank and (b) the neighbour rank
//  latency:   one thread chases a pointer ring in local / remote shared memory
// Usage: bw02_dsmem [iters] [threads]
#include "bw02_common.h"
#include <cooperative_groups.h>
#include <vector>
namespace cg = cooperative_groups;

constexpr int W = 8192;                 // 32 KB per CTA
__device__ __forceinline__ uint32_t mapa(uint32_t a, uint32_t rank) {
  uint32_t r; asm volatile("mapa.shared::cluster.u32 %0, %1, %2;" : "=r"(r) : "r"(a), "r"(rank)); return r;
}
__device__ __forceinline__ float4 lds4(uint32_t a) {
  float4 v; asm volatile("ld.shared.v4.f32 {%0,%1,%2,%3}, [%4];" : "=f"(v.x), "=f"(v.y), "=f"(v.z), "=f"(v.w) : "r"(a)); return v;
}
__device__ __forceinline__ float4 ldc4(uint32_t a) {
  float4 v; asm volatile("ld.shared::cluster.v4.f32 {%0,%1,%2,%3}, [%4];" : "=f"(v.x), "=f"(v.y), "=f"(v.z), "=f"(v.w) : "r"(a)); return v;
}
__device__ __forceinline__ uint32_t ldc1(uint32_t a) {
  uint32_t v; asm volatile("ld.shared::cluster.u32 %0, [%1];" : "=r"(v) : "r"(a) : "memory"); return v;
}
__device__ __forceinline__ uint32_t lds1(uint32_t a) {
  uint32_t v; asm volatile("ld.shared.u32 %0, [%1];" : "=r"(v) : "r"(a) : "memory"); return v;
}

// mode 0 local ld.shared, 1 ld.shared::cluster own rank, 2 ld.shared::cluster rank+1,
// mode 3 as 2 with 4-byte loads
__global__ void bw(int mode, int iters, float *out) {
  __shared__ alignas(16) float buf[W];
  cg::cluster_group cl = cg::this_cluster();
  for (int i = threadIdx.x; i < W; i += blockDim.x) buf[i] = (float)(i & 7);
  cl.sync();
  uint32_t r = cl.block_rank(), nb = cl.num_blocks(), base = sa(buf);
  uint32_t a = mode == 0 ? base : mapa(base, mode == 1 ? r : (r + 1) % nb);
  float4 acc = make_float4(0, 0, 0, 0);
  const int n4 = W / 4, step = blockDim.x;
  if (mode == 3) {                       // 4-byte loads from the neighbour, a warp reads 128 B
    a = mapa(base, (r + 1) % nb);
    for (int it = 0; it < iters; it++) {
      int off = (it * 64) & (W - 1);
#pragma unroll 8
      for (int i = threadIdx.x; i < W; i += step) {
        float v; asm volatile("ld.shared::cluster.f32 %0, [%1];" : "=f"(v) : "r"(a + 4u * ((i + off) & (W - 1))));
        acc.x += v;
      }
    }
    iters = 0;
  }
  for (int it = 0; it < iters; it++) {
    int off = (it * 64) & (n4 - 1);
#pragma unroll 8
    for (int i = threadIdx.x; i < n4; i += step) {
      uint32_t ad = a + 16u * ((i + off) & (n4 - 1));
      float4 v = mode == 0 ? lds4(ad) : ldc4(ad);
      acc.x += v.x; acc.y += v.y; acc.z += v.z; acc.w += v.w;
    }
  }
  cl.sync();
  if (acc.x + acc.y + acc.z + acc.w == -1.f) out[blockIdx.x] = acc.x;
}

// pointer chase: ring with a stride of 33 words through the 32 KB buffer
__global__ void lat(int remote, int steps, long long *cyc) {
  __shared__ alignas(16) uint32_t ring[W];
  cg::cluster_group cl = cg::this_cluster();
  for (int i = threadIdx.x; i < W; i += blockDim.x) ring[i] = 4u * ((i + 33) % W);   // byte offsets
  cl.sync();
  if (threadIdx.x == 0 && cl.block_rank() == 0) {
    uint32_t base = sa(ring);
    uint32_t rb = remote ? mapa(base, 1) : base;
    uint32_t p = 0;
    long long t0 = clock64();
    for (int s = 0; s < steps; s++) p = remote ? ldc1(rb + p) : lds1(rb + p);
    long long t1 = clock64();
    cyc[0] = t1 - t0; cyc[1] = p;
  }
  cl.sync();
}

// bulk copy (the copy engine of TMA) from my shared memory into the neighbour's:
// cp.async.bulk.shared::cluster.shared::cta, completion on the neighbour's mbarrier
constexpr int PB = 16384;                // bytes per bulk copy
__global__ void push(int n, int *bad) {
  __shared__ alignas(128) float src[PB / 4];
  __shared__ alignas(128) float dst[PB / 4];
  __shared__ alignas(8) uint64_t bar;
  cg::cluster_group cl = cg::this_cluster();
  uint32_t r = cl.block_rank(), nb = cl.num_blocks();
  for (int i = threadIdx.x; i < PB / 4; i += blockDim.x) src[i] = (float)(r * 100000 + i);
  if (threadIdx.x == 0) { mbar_init(&bar, 1); mbar_fence_init(); mbar_expect_tx(&bar, n * PB); }
  fence_async_smem();
  cl.sync();                             // all barriers armed, all sources written
  if (threadIdx.x == 0) {
    uint32_t nbr = (r + 1) % nb;
    uint32_t rdst = mapa(sa(dst), nbr), rbar = mapa(sa(&bar), nbr);
    for (int k = 0; k < n; k++)
      asm volatile("cp.async.bulk.shared::cluster.shared::cta.mbarrier::complete_tx::bytes [%0], [%1], %2, [%3];"
                   ::"r"(rdst), "r"(sa(src)), "r"(PB), "r"(rbar) : "memory");
  }
  mbar_wait(&bar, 0);                    // n * PB bytes from my left neighbour have landed
  uint32_t left = (r + nb - 1) % nb;
  for (int i = threadIdx.x; i < PB / 4; i += blockDim.x)
    if (dst[i] != (float)(left * 100000 + i)) atomicAdd(bad, 1);
  cl.sync();
}

template <typename K, typename... A>
static cudaError_t launch_cluster(K kern, int grid, int block, int csize, A... args) {
  cudaLaunchConfig_t cfg = {};
  cfg.gridDim = dim3(grid); cfg.blockDim = dim3(block);
  cudaLaunchAttribute at[1];
  at[0].id = cudaLaunchAttributeClusterDimension;
  at[0].val.clusterDim.x = csize; at[0].val.clusterDim.y = 1; at[0].val.clusterDim.z = 1;
  cfg.attrs = at; cfg.numAttrs = 1;
  return cudaLaunchKernelEx(&cfg, kern, args...);
}

int main(int argc, char **argv) {
  int iters = argc > 1 ? atoi(argv[1]) : 2000, threads = argc > 2 ? atoi(argv[2]) : 512;
  CK(cudaFree(0));
  cudaDeviceProp p; CK(cudaGetDeviceProperties(&p, 0));
  int clk; CK(cudaDeviceGetAttribute(&clk, cudaDevAttrClockRate, 0));
  CK(cudaFuncSetAttribute(bw, cudaFuncAttributeNonPortableClusterSizeAllowed, 1));
  printf("device %s SMs %d, %d threads per CTA, iters %d\n", p.name, p.multiProcessorCount, threads, iters);
  long long *dc; CK(cudaMalloc(&dc, 16));
  for (int remote = 0; remote < 2; remote++) {
    int steps = 4096; long long best = 1LL << 62;
    for (int rep = 0; rep < 5; rep++) {
      CK(launch_cluster(lat, 2, 32, 2, remote, steps, dc)); CK(cudaDeviceSynchronize());
      long long h[2]; CK(cudaMemcpy(h, dc, 16, cudaMemcpyDeviceToHost)); if (h[0] < best) best = h[0];
    }
    printf("latency %-28s %6.1f cycles per dependent load\n",
           remote ? "ld.shared::cluster, rank 1" : "ld.shared, local", (double)best / steps);
  }
  float *dout; CK(cudaMalloc(&dout, 4096 * 4));
  Timer tm;
  const char *mn[4] = {"ld.shared (local)", "ld.shared::cluster own rank", "ld.shared::cluster rank+1",
                       "ld.shared::cluster.f32 rank+1"};
  for (int c : {1, 2, 4, 8}) for (int mode = 0; mode < 4; mode++) {
    int grid = 384;
    float best = 1e30f;
    for (int rep = 0; rep < 5; rep++) {
      tm.start(); CK(launch_cluster(bw, grid, threads, c, mode, iters, dout)); best = fminf(best, tm.stop());
    }
    CK(cudaGetLastError());
    double bytes = (double)grid * iters * W * 4;
    printf("C=%d %-30s %9.3f ms %8.1f GB/s total %6.1f B/clk/SM\n", c, mn[mode], best, bytes / (best * 1e6),
           bytes / (best * 1e-3) / p.multiProcessorCount / (clk * 1e3));
  }
  int *dbad; CK(cudaMalloc(&dbad, 4));
  for (int c : {2, 4, 8}) {
    int n = 48, grid = 384; float best = 1e30f;
    CK(cudaMemset(dbad, 0, 4));
    for (int rep = 0; rep < 5; rep++) { tm.start(); CK(launch_cluster(push, grid, 128, c, n, dbad)); best = fminf(best, tm.stop()); }
    CK(cudaGetLastError());
    int bad; CK(cudaMemcpy(&bad, dbad, 4, cudaMemcpyDeviceToHost));
    double bytes = (double)grid * n * PB;
    printf("C=%d bulk copy to neighbour (%d x %d B per CTA) %8.3f ms %8.1f GB/s total %6.1f B/clk/SM %s\n", c, n, PB,
           best, bytes / (best * 1e6), bytes / (best * 1e-3) / p.multiProcessorCount / (clk * 1e3), bad ? "WRONG" : "ok");
  }
  CK(cudaFree(dbad));
  CK(cudaFree(dc)); CK(cudaFree(dout));
  return 0;
}
