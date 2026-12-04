// NVSHMEM (pip nvidia-nvshmem-cu13): one PE, symmetric heap allocation, device-side nvshmem_int_p to itself
#include <cstdio>
#include <nvshmem.h>
#include <nvshmemx.h>
__global__ void put(int *dst) { int me = nvshmem_my_pe(); nvshmem_int_p(dst + threadIdx.x, 100 + threadIdx.x, me); }
int main() {
  nvshmem_init(); int me = nvshmem_my_pe(), np = nvshmem_n_pes(); int *s = (int *)nvshmem_malloc(32 * sizeof(int));
  put<<<1, 32>>>(s); nvshmemx_barrier_all_on_stream(0); cudaDeviceSynchronize(); int h[32]; cudaMemcpy(h, s, sizeof h, cudaMemcpyDeviceToHost);
  int ma, mi; nvshmem_info_get_version(&ma, &mi);
  printf("NVSHMEM %s v%d.%d pe %d of %d, h[31]=%d\n", h[31] == 131 ? "PASS" : "FAIL", ma, mi, me, np, h[31]); nvshmem_free(s); nvshmem_finalize(); return 0;
}
