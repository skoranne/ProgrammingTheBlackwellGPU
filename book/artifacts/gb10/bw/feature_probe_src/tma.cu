#include <cuda.h>
#include <cstdint>
__global__ void k(const __grid_constant__ CUtensorMap m, float *out) {
  __shared__ alignas(128) float s[32*32];
  __shared__ alignas(8) uint64_t bar;
  uint32_t sa = (uint32_t)__cvta_generic_to_shared(s), ba = (uint32_t)__cvta_generic_to_shared(&bar);
  if (threadIdx.x == 0) {
    asm volatile("mbarrier.init.shared.b64 [%0], 1;" :: "r"(ba));
    asm volatile("mbarrier.arrive.expect_tx.shared.b64 _, [%0], 4096;" :: "r"(ba));
    asm volatile("cp.async.bulk.tensor.2d.shared::cluster.global.mbarrier::complete_tx::bytes [%0], [%1, {%2, %3}], [%4];"
                 :: "r"(sa), "l"(&m), "r"(0), "r"(0), "r"(ba) : "memory");
    asm volatile("{ .reg .pred p; W: mbarrier.try_wait.parity.shared.b64 p, [%0], 0; @!p bra W; }" :: "r"(ba));
  }
  __syncthreads(); out[threadIdx.x] = s[threadIdx.x];
}
