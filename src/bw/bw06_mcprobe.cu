// bw06_mcprobe.cu : how long does one TMA load take on the GB10, with and
// without .multicast::cluster?  One cluster of 2 CTAs; CTA rank r loads an
// 8 KB box (64 rows x 128 bytes) ITERS times, waiting on its mbarrier after
// each load.  mode 0: plain TMA into its own shared memory; mode 1: multicast
// with mask = own CTA only; mode 2: multicast to both CTAs, each CTA loading
// one half (the pattern of mma_tma_mc).  One thread per CTA.  Prints
// microseconds per load.
//   nvcc -O3 -std=c++17 -arch=sm_121a bw06_mcprobe.cu -o bw06_mcprobe -lcuda
#include "bw06_mma_kernels.cuh"

__global__ void __cluster_dims__(2, 1, 1) probe(const __grid_constant__ CUtensorMap map, int mode,
                                                int iters, long long *cycles) {
  extern __shared__ uint8_t smem_raw[];
  __shared__ __align__(8) uint64_t bar;
  const uint32_t s0 = ((uint32_t)__cvta_generic_to_shared(smem_raw) + 1023) & ~1023u;
  const uint32_t b = (uint32_t)__cvta_generic_to_shared(&bar);
  const uint32_t rank = cluster_rank();
  if (threadIdx.x == 0) {
    mbar_init(b, 1);
    asm volatile("fence.mbarrier_init.release.cluster;" ::: "memory");
  }
  cluster_sync_all();
  long long t0 = clock64();
  if (threadIdx.x == 0) {
    for (int i = 0; i < iters; i++) {
      // mode 2: each CTA receives its own half and the peer's half (16 KB)
      mbar_expect_tx(b, mode == 2 ? 16384 : 8192);
      if (mode == 0) tma_load_2d(s0, &map, 0, 64 * rank, b);
      if (mode == 1) tma_load_2d_mc(s0, &map, 0, 64 * rank, b, (uint16_t)(1u << rank));
      if (mode == 2) tma_load_2d_mc(s0 + rank * 8192, &map, 0, 64 * rank, b, (uint16_t)0x3);
      mbar_wait(b, i & 1);
      if (mode == 2) {  // both CTAs must be done before the next round reuses the buffers
        asm volatile("barrier.cluster.arrive.release; barrier.cluster.wait.acquire;" ::: "memory");
      }
    }
  }
  long long t1 = clock64();
  if (threadIdx.x == 0) cycles[rank] = t1 - t0;
  cluster_sync_all();
}

int main() {
  const int rows = 128, K = 64;  // fp16 128 x 64 = two 8 KB boxes
  void *d;
  CK(cudaMalloc(&d, rows * K * 2));
  CK(cudaMemset(d, 0, rows * K * 2));
  CUtensorMap m = make_map(d, rows, K, 0, 64);
  long long *dc;
  CK(cudaMalloc(&dc, 16));
  CK(cudaFuncSetAttribute(probe, cudaFuncAttributeMaxDynamicSharedMemorySize, 32768));
  int clk;
  CK(cudaDeviceGetAttribute(&clk, cudaDevAttrClockRate, 0));
  const char *name[3] = {"plain TMA, own CTA", "multicast, mask=own CTA", "multicast, mask=both"};
  for (int mode = 0; mode < 3; mode++) {
    int iters = mode == 0 ? 1000 : 4;
    probe<<<2, 1, 32768>>>(m, mode, iters, dc);
    KCHECK();
    CK(cudaDeviceSynchronize());
    cudaEvent_t a, b;
    CK(cudaEventCreate(&a));
    CK(cudaEventCreate(&b));
    CK(cudaEventRecord(a));
    probe<<<2, 1, 32768>>>(m, mode, iters, dc);
    CK(cudaEventRecord(b));
    CK(cudaEventSynchronize(b));
    KCHECK();
    float ms;
    CK(cudaEventElapsedTime(&ms, a, b));
    long long c[2];
    CK(cudaMemcpy(c, dc, 16, cudaMemcpyDeviceToHost));
    printf("%-26s iters %5d  %10.3f us/load (events)  %12.0f cycles/load (clock64, CTA 0)\n",
           name[mode], iters, ms * 1e3 / iters, (double)c[0] / iters);
  }
  return 0;
}
