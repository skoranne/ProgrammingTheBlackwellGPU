// bw02_cluster.cu : thread block clusters on the GB10.
//  (1) cluster-size limits: cudaOccupancyMaxPotentialClusterSize, MaxActiveClusters
//  (2) where the CTAs of a cluster run (%smid, %cluster_ctarank)
//  (3) distributed shared memory (DSMEM) read bandwidth: local / own rank via
//      the cluster window / neighbour CTA
//  (4) TMA multicast: each CTA loads one slice of a tile and multicasts it to all
// Usage: bw02_cluster [iters]
#include "bw02_common.h"
#include <cooperative_groups.h>
#include <vector>
#include <map>
#include <set>
namespace cg = cooperative_groups;

__device__ __forceinline__ uint32_t smid() { uint32_t r; asm volatile("mov.u32 %0, %%smid;" : "=r"(r)); return r; }

// ---- (2) placement ---------------------------------------------------------
__global__ void where(int *rec) {
  cg::cluster_group cl = cg::this_cluster();
  if (threadIdx.x == 0) {
    int b = blockIdx.x;
    rec[3 * b] = smid(); rec[3 * b + 1] = cl.block_rank(); rec[3 * b + 2] = b / cl.num_blocks();
  }
}

// ---- (3) DSMEM read bandwidth ----------------------------------------------
// mode 0: read own buffer through ordinary shared addresses
// mode 1: read own buffer through map_shared_rank(own rank) (shared::cluster window)
// mode 2: read the buffer of CTA (rank + 1) mod cluster size
constexpr int W = 8192;   // floats per CTA buffer = 32 KB
__global__ void __launch_bounds__(256) dsmem_read(int mode, int iters, float *out) {
  __shared__ alignas(16) float buf[W];
  cg::cluster_group cl = cg::this_cluster();
  for (int i = threadIdx.x; i < W; i += blockDim.x) buf[i] = (float)(i & 7);
  cl.sync();                                     // all buffers written, all CTAs resident
  unsigned r = cl.block_rank(), nb = cl.num_blocks();
  const float *src = buf;
  if (mode == 1) src = cl.map_shared_rank(buf, r);
  if (mode == 2) src = cl.map_shared_rank(buf, (r + 1) % nb);
  const float4 *s4 = (const float4 *)src;
  float4 acc = make_float4(0, 0, 0, 0);
  for (int it = 0; it < iters; it++) {
    int off = (it * 64) & (W / 4 - 1);           // rotate so loads cannot be hoisted
    for (int i = threadIdx.x; i < W / 4; i += blockDim.x) {
      float4 v = s4[(i + off) & (W / 4 - 1)];
      acc.x += v.x; acc.y += v.y; acc.z += v.z; acc.w += v.w;
    }
  }
  cl.sync();                                     // keep my buffer alive for my readers
  if (acc.x + acc.y + acc.z + acc.w == -1.f) out[blockIdx.x] = acc.x;   // never true
}

// ---- (4) TMA multicast -----------------------------------------------------
// tile of 48 rows x 32 floats; CTA k of a cluster of C loads rows [k*48/C, (k+1)*48/C)
// and multicasts them to every CTA (ctaMask = all ones), so each CTA receives the tile
constexpr int MR = 48, MC = 32;
__global__ void multicast(const __grid_constant__ CUtensorMap m, int *bad) {
  __shared__ alignas(1024) float tile[MR * MC];
  __shared__ alignas(8) uint64_t bar;
  cg::cluster_group cl = cg::this_cluster();
  unsigned r = cl.block_rank(), C = cl.num_blocks();
  int rows = MR / C;
  if (threadIdx.x == 0) {
    mbar_init(&bar, 1);
    mbar_fence_init();
    mbar_expect_tx(&bar, MR * MC * 4);           // the whole tile arrives here, from C sources
  }
  cl.sync();                                     // every CTA's barrier is armed before any copy
  if (threadIdx.x == 0) {
    uint16_t mask = (uint16_t)((1u << C) - 1);
    int ty = (blockIdx.x / C) * MR + r * rows;   // cluster c handles tile c
    asm volatile("cp.async.bulk.tensor.2d.shared::cluster.global.mbarrier::complete_tx::bytes"
                 ".multicast::cluster [%0], [%1, {%2, %3}], [%4], %5;"
                 ::"r"(sa(tile + r * rows * MC)), "l"(&m), "r"(0), "r"(ty), "r"(sa(&bar)), "h"(mask)
                 : "memory");
  }
  mbar_wait(&bar, 0);
  int base = (blockIdx.x / C) * MR;
  for (int i = threadIdx.x; i < MR * MC; i += blockDim.x) {
    float want = (float)((base + i / MC) * 1000 + i % MC);
    if (tile[i] != want) atomicAdd(bad, 1);
  }
  cl.sync();                                     // no CTA exits while others may still write into it
}

template <typename K, typename... A>
static cudaError_t launch_cluster(K kern, int grid, int block, int csize, size_t smem, A... args) {
  cudaLaunchConfig_t cfg = {};
  cfg.gridDim = dim3(grid); cfg.blockDim = dim3(block); cfg.dynamicSmemBytes = smem;
  cudaLaunchAttribute at[1];
  at[0].id = cudaLaunchAttributeClusterDimension;
  at[0].val.clusterDim.x = csize; at[0].val.clusterDim.y = 1; at[0].val.clusterDim.z = 1;
  cfg.attrs = at; cfg.numAttrs = 1;
  return cudaLaunchKernelEx(&cfg, kern, args...);
}

int main(int argc, char **argv) {
  int iters = argc > 1 ? atoi(argv[1]) : 2000;
  CK(cudaFree(0));
  cudaDeviceProp p; CK(cudaGetDeviceProperties(&p, 0));
  int clk_khz = 0; CK(cudaDeviceGetAttribute(&clk_khz, cudaDevAttrClockRate, 0));
  int clusterLaunch = 0; CK(cudaDeviceGetAttribute(&clusterLaunch, cudaDevAttrClusterLaunch, 0));
  printf("device %s cc %d.%d SMs %d clusterLaunch=%d smemPerSM=%zu smemPerBlockOptin=%zu\n", p.name,
         p.major, p.minor, p.multiProcessorCount, clusterLaunch, p.sharedMemPerMultiprocessor,
         p.sharedMemPerBlockOptin);

  // ---- (1) limits
  for (int np = 0; np < 2; np++) {
    CK(cudaFuncSetAttribute(dsmem_read, cudaFuncAttributeNonPortableClusterSizeAllowed, np));
    for (size_t dsm : {0, 32768, 65536}) {
      CK(cudaFuncSetAttribute(dsmem_read, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)dsm));
      cudaLaunchConfig_t cfg = {}; cfg.gridDim = dim3(256); cfg.blockDim = dim3(256);
      cfg.dynamicSmemBytes = dsm;
      int maxc = 0; CK(cudaOccupancyMaxPotentialClusterSize(&maxc, dsmem_read, &cfg));
      printf("nonportable=%d dyn_smem=%6zu (+32 KB static): max potential cluster size %d; active clusters:",
             np, dsm, maxc);
      for (int c : {1, 2, 4, 8, 12}) {
        if (c > maxc) break;
        cudaLaunchAttribute at; at.id = cudaLaunchAttributeClusterDimension;
        at.val.clusterDim.x = c; at.val.clusterDim.y = 1; at.val.clusterDim.z = 1;
        cfg.attrs = &at; cfg.numAttrs = 1; cfg.gridDim = dim3(c * 64);
        int act = 0; CK(cudaOccupancyMaxActiveClusters(&act, dsmem_read, &cfg));
        printf("  C=%d:%d", c, act);
        cfg.attrs = nullptr; cfg.numAttrs = 0;
      }
      printf("\n");
    }
  }
  CK(cudaFuncSetAttribute(dsmem_read, cudaFuncAttributeMaxDynamicSharedMemorySize, 0));
  CK(cudaFuncSetAttribute(dsmem_read, cudaFuncAttributeNonPortableClusterSizeAllowed, 1));
  CK(cudaFuncSetAttribute(where, cudaFuncAttributeNonPortableClusterSizeAllowed, 1));
  CK(cudaFuncSetAttribute(multicast, cudaFuncAttributeNonPortableClusterSizeAllowed, 1));

  // ---- (2) placement of CTAs of clusters
  int *drec; CK(cudaMalloc(&drec, 3 * 4 * 1024));
  for (int c : {2, 4, 8, 12, 16}) {
    int grid = 96 / c * c;
    cudaError_t e = launch_cluster(where, grid, 32, c, 0, drec);
    if (e != cudaSuccess) { printf("cluster %d launch: %s\n", c, cudaGetErrorString(e)); cudaGetLastError(); continue; }
    CK(cudaDeviceSynchronize());
    std::vector<int> rec(3 * grid); CK(cudaMemcpy(rec.data(), drec, rec.size() * 4, cudaMemcpyDeviceToHost));
    printf("cluster %2d: first clusters ->", c);
    for (int k = 0; k < 3; k++) {
      printf("  [");
      for (int j = 0; j < c; j++) printf("%s%d", j ? " " : "", rec[3 * (k * c + j)]);
      printf("]");
    }
    std::set<int> sms; for (int b = 0; b < grid; b++) sms.insert(rec[3 * b]);
    printf("   (%zu distinct SMs over %d CTAs)\n", sms.size(), grid);
  }

  // ---- (3) DSMEM bandwidth
  float *dout; CK(cudaMalloc(&dout, 4096 * 4));
  Timer tm;
  const char *mname[3] = {"local ld.shared", "own rank via cluster window", "neighbour CTA (DSMEM)"};
  for (int c : {1, 2, 4, 8, 12}) {
    for (int mode = 0; mode < 3; mode++) {
      int grid = 48 * 8 / c * c;      // 384 CTAs
      float best = 1e30f; cudaError_t e = cudaSuccess;
      for (int rep = 0; rep < 5 && e == cudaSuccess; rep++) {
        tm.start(); e = launch_cluster(dsmem_read, grid, 256, c, 0, mode, iters, dout);
        float ms = tm.stop(); if (e == cudaSuccess) best = fminf(best, ms);
      }
      if (e != cudaSuccess) { printf("C=%2d %-30s launch: %s\n", c, mname[mode], cudaGetErrorString(e)); cudaGetLastError(); break; }
      CK(cudaDeviceSynchronize());
      double bytes = (double)grid * iters * W * 4;
      printf("C=%2d %-30s %8.3f ms  %8.1f GB/s total  %6.1f GB/s per SM  %5.1f B/clk/SM\n", c, mname[mode], best,
             bytes / (best * 1e6), bytes / (best * 1e6) / p.multiProcessorCount,
             bytes / (best * 1e-3) / p.multiProcessorCount / (clk_khz * 1e3));
    }
  }

  // ---- (4) TMA multicast correctness
  int ntiles = 96, rowsT = ntiles * MR;
  std::vector<float> h((size_t)rowsT * MC);
  for (int y = 0; y < rowsT; y++) for (int x = 0; x < MC; x++) h[(size_t)y * MC + x] = (float)(y * 1000 + x);
  float *dt; CK(cudaMalloc(&dt, h.size() * 4)); CK(cudaMemcpy(dt, h.data(), h.size() * 4, cudaMemcpyHostToDevice));
  int *dbad; CK(cudaMalloc(&dbad, 4));
  for (int c : {2, 4, 8, 12}) {
    CUtensorMap m = make_map_2d(dt, rowsT, MC, MR / c, MC, CU_TENSOR_MAP_SWIZZLE_NONE);
    CK(cudaMemset(dbad, 0, 4));
    cudaError_t e = launch_cluster(multicast, ntiles * c, 128, c, 0, m, dbad);
    if (e != cudaSuccess) { printf("multicast C=%d launch: %s\n", c, cudaGetErrorString(e)); cudaGetLastError(); continue; }
    CK(cudaDeviceSynchronize());
    int bad; CK(cudaMemcpy(&bad, dbad, 4, cudaMemcpyDeviceToHost));
    printf("TMA multicast, cluster %2d: %d tiles, each CTA received %d B from %d sources: %s (%d bad words)\n",
           c, ntiles, MR * MC * 4, c, bad ? "WRONG" : "ok", bad);
  }
  CK(cudaFree(drec)); CK(cudaFree(dout)); CK(cudaFree(dt)); CK(cudaFree(dbad));
  return 0;
}
