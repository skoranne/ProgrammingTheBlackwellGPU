// bw02_clc.cu : Cluster Launch Control (work stealing) on the GB10.
// A grid of NB blocks, one work item per block index.  Each running CTA asks
// the hardware (clusterlaunchcontrol.try_cancel) to cancel a block that has not
// started yet and, if that succeeds, processes the cancelled block's index itself.
// We record how many CTAs physically started and how many items each processed.
// Usage: bw02_clc [items] [floats_per_item] [reps]
#include "bw02_common.h"
#include <vector>
#include <algorithm>

__device__ __forceinline__ void clc_try_cancel(void *resp, uint64_t *bar) {
  asm volatile("clusterlaunchcontrol.try_cancel.async.shared::cta.mbarrier::complete_tx::bytes.b128 [%0], [%1];"
               ::"r"(sa(resp)), "r"(sa(bar)) : "memory");
}
// decode the 16-byte response: (cancelled?, first ctaid.x of the cancelled cluster)
__device__ __forceinline__ void clc_query(const void *resp, uint32_t &ok, uint32_t &x) {
  asm volatile("{ .reg .b128 r; .reg .b64 lo, hi; .reg .pred p;\n\t"
               "ld.shared.v2.b64 {lo, hi}, [%2];\n\t"
               "mov.b128 r, {lo, hi};\n\t"
               "clusterlaunchcontrol.query_cancel.is_canceled.pred.b128 p, r;\n\t"
               "selp.u32 %0, 1, 0, p;\n\t"
               "mov.u32 %1, 0;\n\t"
               "@p clusterlaunchcontrol.query_cancel.get_first_ctaid::x.b32.b128 %1, r;\n\t}"
               : "=r"(ok), "=r"(x) : "r"(sa(resp)) : "memory");
}

__device__ __forceinline__ void work(float *x, int item, int per) {
  float *p = x + (size_t)item * per;
  for (int i = threadIdx.x; i < per; i += blockDim.x) {
    float v = p[i];
#pragma unroll 4
    for (int k = 0; k < 16; k++) v = v * 0.999f + 0.001f;   // some arithmetic per element
    p[i] = v;
  }
}

__global__ void clc_kernel(float *x, int per, int *done, int *count_by_cta, unsigned *smid_by_cta) {
  __shared__ alignas(16) uint4 resp;
  __shared__ alignas(8) uint64_t bar;
  if (threadIdx.x == 0) { mbar_init(&bar, 1); mbar_fence_init(); }
  __syncthreads();
  int item = blockIdx.x, n = 0;
  uint32_t phase = 0;
  while (true) {
    __syncthreads();                               // previous response fully consumed
    if (threadIdx.x == 0) {
      fence_async_smem();                          // generic reads of resp before async write
      mbar_expect_tx(&bar, 16);
      clc_try_cancel(&resp, &bar);                 // runs in the background ...
    }
    work(x, item, per);                            // ... while we do the current item
    if (threadIdx.x == 0) { atomicAdd(&done[item], 1); n++; }
    mbar_wait(&bar, phase); phase ^= 1;
    uint32_t ok, nx; clc_query(&resp, ok, nx);
    if (!ok) break;                                // no unstarted block left (or preempted)
    item = (int)nx;
  }
  if (threadIdx.x == 0) {
    count_by_cta[blockIdx.x] = n;
    unsigned s; asm volatile("mov.u32 %0, %%smid;" : "=r"(s)); smid_by_cta[blockIdx.x] = s;
  }
}
// reference: one item per block, no stealing
__global__ void plain_kernel(float *x, int per, int *done) {
  work(x, blockIdx.x, per);
  if (threadIdx.x == 0) atomicAdd(&done[blockIdx.x], 1);
}

int main(int argc, char **argv) {
  int items = argc > 1 ? atoi(argv[1]) : 48 * 256, per = argc > 2 ? atoi(argv[2]) : 4096;
  int reps = argc > 3 ? atoi(argv[3]) : 5;
  CK(cudaFree(0));
  cudaDeviceProp p; CK(cudaGetDeviceProperties(&p, 0));
  printf("device %s SMs %d  items %d x %d floats (%.0f MiB)\n", p.name, p.multiProcessorCount, items, per,
         (double)items * per * 4 / 1048576);
  float *dx; int *ddone, *dcnt; unsigned *dsm;
  CK(cudaMalloc(&dx, (size_t)items * per * 4)); CK(cudaMemset(dx, 0, (size_t)items * per * 4));
  CK(cudaMalloc(&ddone, items * 4)); CK(cudaMalloc(&dcnt, items * 4)); CK(cudaMalloc(&dsm, items * 4));
  std::vector<int> done(items), cnt(items);
  std::vector<unsigned> sm(items);
  Timer tm;
  for (int rep = 0; rep < reps; rep++) {
    CK(cudaMemset(ddone, 0, items * 4)); CK(cudaMemset(dcnt, 0xff, items * 4));
    tm.start(); clc_kernel<<<items, 256>>>(dx, per, ddone, dcnt, dsm); float ms = tm.stop();
    CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
    CK(cudaMemcpy(done.data(), ddone, items * 4, cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(cnt.data(), dcnt, items * 4, cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(sm.data(), dsm, items * 4, cudaMemcpyDeviceToHost));
    int once = 0, started = 0, mx = 0; long sum = 0;
    for (int i = 0; i < items; i++) { once += done[i] == 1; if (cnt[i] >= 0) { started++; sum += cnt[i]; mx = std::max(mx, cnt[i]); } }
    std::vector<int> per_sm(256, 0); for (int i = 0; i < items; i++) if (cnt[i] >= 0) per_sm[sm[i] & 255] += cnt[i];
    int smin = 1 << 30, smax = 0; for (int s = 0; s < p.multiProcessorCount; s++) { smin = std::min(smin, per_sm[s]); smax = std::max(smax, per_sm[s]); }
    printf("CLC   %8.3f ms  items processed exactly once: %d/%d  CTAs started: %d  items per started CTA: avg %.1f max %d  items per SM: %d..%d\n",
           ms, once, items, started, (double)sum / started, mx, smin, smax);
    CK(cudaMemset(ddone, 0, items * 4));
    tm.start(); plain_kernel<<<items, 256>>>(dx, per, ddone); ms = tm.stop();
    CK(cudaGetLastError());
    CK(cudaMemcpy(done.data(), ddone, items * 4, cudaMemcpyDeviceToHost));
    once = 0; for (int i = 0; i < items; i++) once += done[i] == 1;
    printf("plain %8.3f ms  items processed exactly once: %d/%d  CTAs started: %d\n", ms, once, items, items);
  }
  CK(cudaFree(dx)); CK(cudaFree(ddone)); CK(cudaFree(dcnt)); CK(cudaFree(dsm));
  return 0;
}
