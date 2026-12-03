// bw02_multicast.cu : does TMA multicast save time on the GB10?
// Every CTA of a cluster needs the same sequence of 16 KB tiles (64 x 64 floats).
//   mode 0: each CTA loads every tile itself (the tile is read C times from L2)
//   mode 1: CTA k loads slice k (64/C rows) and multicasts it to all C CTAs
// Rounds of NB = 4 tiles; a cluster barrier per round keeps buffers safe.
// Usage: bw02_multicast [rounds] [rounds_for_multicast]
#include "bw02_common.h"
#include <cooperative_groups.h>
#include <vector>
namespace cg = cooperative_groups;

// with -DTESTWAIT the waits poll with mbarrier.test_wait (never suspends) instead of try_wait
__device__ __forceinline__ void wait_bar(uint64_t *b, uint32_t parity) {
#ifdef TESTWAIT
  uint32_t ok;
  do {
    asm volatile("{ .reg .pred p; mbarrier.test_wait.parity.shared::cta.b64 p, [%1], %2;"
                 " selp.u32 %0, 1, 0, p; }" : "=r"(ok) : "r"(sa(b)), "r"(parity) : "memory");
  } while (!ok);
#else
  mbar_wait(b, parity);
#endif
}
constexpr int TR = 64, TC = 64, TB = TR * TC * 4, NB = 4;

__global__ void mc(const __grid_constant__ CUtensorMap full, const __grid_constant__ CUtensorMap slice,
                   int mode, int rounds, float *out) {
  extern __shared__ __align__(1024) unsigned char dyn[];
  float *buf = (float *)(((uintptr_t)dyn + 1023) & ~(uintptr_t)1023);
  __shared__ alignas(8) uint64_t bar[NB];
  cg::cluster_group cl = cg::this_cluster();
  unsigned r = cl.block_rank(), C = cl.num_blocks();
  int cid = blockIdx.x / C, rows = TR / C;
  if (threadIdx.x == 0) { for (int j = 0; j < NB; j++) mbar_init(&bar[j], 1); mbar_fence_init(); }
  float acc = 0.f;
  for (int rd = 0; rd < rounds; rd++) {
    if (threadIdx.x == 0) for (int j = 0; j < NB; j++) mbar_expect_tx(&bar[j], TB);
    cl.sync();                                     // all armed; previous round consumed everywhere
    if (threadIdx.x == 0) {
      uint16_t mask = (uint16_t)((1u << C) - 1);
      for (int j = 0; j < NB; j++) {
        int t = (cid * rounds + rd) * NB + j;      // tile index of this cluster
        float *dst = buf + j * TR * TC;
        if (mode == 0) tma_load_2d(dst, &full, 0, t * TR, &bar[j]);
        else
          asm volatile("cp.async.bulk.tensor.2d.shared::cluster.global.mbarrier::complete_tx::bytes"
                       ".multicast::cluster [%0], [%1, {%2, %3}], [%4], %5;"
                       ::"r"(sa(dst + r * rows * TC)), "l"(&slice), "r"(0), "r"(t * TR + (int)r * rows),
                         "r"(sa(&bar[j])), "h"(mask) : "memory");
      }
    }
    for (int j = 0; j < NB; j++) {
      wait_bar(&bar[j], rd & 1);
      acc += buf[j * TR * TC + (threadIdx.x * 33) % (TR * TC)];   // touch the tile
    }
  }
  cl.sync();
  if (acc == -1.f) out[blockIdx.x] = acc;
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
  setvbuf(stdout, NULL, _IOLBF, 0);
  int rounds = argc > 1 ? atoi(argv[1]) : 64;
  int rounds_mc = argc > 2 ? atoi(argv[2]) : rounds;   // multicast is emulated on sm_12x: keep it short
  CK(cudaFree(0));
  cudaDeviceProp p; CK(cudaGetDeviceProperties(&p, 0));
  size_t smem = NB * TB + 1024;
  CK(cudaFuncSetAttribute(mc, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem));
  CK(cudaFuncSetAttribute(mc, cudaFuncAttributeNonPortableClusterSizeAllowed, 1));
  int maxclusters = 48;                                  // upper bound on clusters in any run
  size_t rowsTotal = (size_t)maxclusters * rounds * NB * TR;
  printf("device %s, %d rounds of %d tiles of %d B per CTA, matrix %.0f MiB\n", p.name, rounds, NB, TB,
         rowsTotal * TC * 4.0 / 1048576);
  float *da, *dout;
  CK(cudaMalloc(&da, rowsTotal * TC * 4)); CK(cudaMemset(da, 0, rowsTotal * TC * 4));
  CK(cudaMalloc(&dout, 4096 * 4));
  CUtensorMap full = make_map_2d(da, rowsTotal, TC, TR, TC, CU_TENSOR_MAP_SWIZZLE_NONE);
  Timer tm;
  for (int c : {1, 2, 4, 8}) {
    cudaLaunchConfig_t cfg = {}; cfg.gridDim = dim3(c * 8); cfg.blockDim = dim3(128); cfg.dynamicSmemBytes = smem;
    cudaLaunchAttribute at; at.id = cudaLaunchAttributeClusterDimension;
    at.val.clusterDim.x = c; at.val.clusterDim.y = 1; at.val.clusterDim.z = 1; cfg.attrs = &at; cfg.numAttrs = 1;
    int act = 0; CK(cudaOccupancyMaxActiveClusters(&act, mc, &cfg));
    if (act > maxclusters) act = maxclusters;
    int grid = act * c;
    CUtensorMap slice = make_map_2d(da, rowsTotal, TC, TR / c, TC, CU_TENSOR_MAP_SWIZZLE_NONE);
    for (int mode = 0; mode < (c == 1 ? 1 : 2); mode++) {
      float best = 1e30f;
      int rr = mode ? rounds_mc : rounds;
      for (int rep = 0; rep < (mode ? 2 : 5); rep++) {
        tm.start(); CK(launch_cluster(mc, grid, 128, c, smem, full, slice, mode, rr, dout));
        best = fminf(best, tm.stop());
      }
      CK(cudaGetLastError());
      double delivered = (double)grid * rr * NB * TB;           // bytes landing in shared memory
      double fromL2 = mode == 0 ? delivered : delivered / c;        // bytes the TMA requested
      printf("C=%d %-22s %3d CTAs %4d rounds %10.3f ms  delivered %7.1f GB/s  requested from L2 %7.1f GB/s\n", c,
             mode ? "multicast slices" : "each CTA loads tile", grid, rr, best, delivered / (best * 1e6),
             fromL2 / (best * 1e6));
    }
  }
  CK(cudaFree(da)); CK(cudaFree(dout));
  return 0;
}
