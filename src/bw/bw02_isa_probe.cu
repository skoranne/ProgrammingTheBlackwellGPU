// bw02_isa_probe.cu : compile-only probe of data-movement instructions per target.
// nvcc -arch=<sm> -cubin -DP_<NAME> bw02_isa_probe.cu
#include <cuda.h>
#include <cstdint>
__global__ void probe(const __grid_constant__ CUtensorMap m, float *g, int *out) {
  __shared__ alignas(1024) float s[1024];
  __shared__ alignas(8) uint64_t bar;
  uint32_t sa = (uint32_t)__cvta_generic_to_shared(s), ba = (uint32_t)__cvta_generic_to_shared(&bar);
#if defined(P_SETMAXNREG)
  asm volatile("setmaxnreg.inc.sync.aligned.u32 232;");
#elif defined(P_IM2COL)
  asm volatile("cp.async.bulk.tensor.4d.shared::cluster.global.im2col.mbarrier::complete_tx::bytes [%0], [%1, {%2, %2, %2, %2}], [%3], {%4, %4};"
               :: "r"(sa), "l"(&m), "r"(0), "r"(ba), "h"((uint16_t)0) : "memory");
#elif defined(P_REDUCE_TENSOR)
  asm volatile("cp.reduce.async.bulk.tensor.2d.global.shared::cta.add.tile.bulk_group [%0, {%1, %1}], [%2];" :: "l"(&m), "r"(0), "r"(sa) : "memory");
#elif defined(P_REDUCE_BULK)
  asm volatile("cp.reduce.async.bulk.global.shared::cta.bulk_group.add.f32 [%0], [%1], 4096;" :: "l"(g), "r"(sa) : "memory");
#elif defined(P_BULK_1D)
  asm volatile("cp.async.bulk.shared::cluster.global.mbarrier::complete_tx::bytes [%0], [%1], 4096, [%2];" :: "r"(sa), "l"(g), "r"(ba) : "memory");
#elif defined(P_PREFETCH_TENSOR)
  asm volatile("cp.async.bulk.prefetch.tensor.2d.L2.global [%0, {%1, %1}];" :: "l"(&m), "r"(0) : "memory");
#elif defined(P_ELECT)
  uint32_t p; asm volatile("{ .reg .pred q; elect.sync _|q, 0xffffffff; selp.u32 %0, 1, 0, q; }" : "=r"(p)); out[threadIdx.x] = p;
#elif defined(P_ST_ASYNC)
  asm volatile("st.async.shared::cluster.mbarrier::complete_tx::bytes.u32 [%0], %1, [%2];" :: "r"(sa), "r"(1), "r"(ba) : "memory");
#elif defined(P_STMATRIX)
  asm volatile("stmatrix.sync.aligned.m8n8.x1.shared.b16 [%0], {%1};" :: "r"(sa), "r"(0) : "memory");
#elif defined(P_TENSORMAP_REPLACE)
  asm volatile("tensormap.replace.tile.global_address.global.b1024.b64 [%0], %1;" :: "l"(g), "l"(g) : "memory");
#endif
  out[0] = (int)s[threadIdx.x];
}
