// bw06_tcgen05_sm100a.cu : the datacenter-Blackwell (sm_100a, B200/B300) data
// path of one GEMM tile, written with raw PTX.  COMPILE-ONLY: the GB10
// (sm_121a) has no tcgen05 instructions and no tensor memory, so this kernel
// was never run by us; it is here to show the instructions and their order.
//   nvcc -O3 -std=c++17 -arch=sm_100a -cubin bw06_tcgen05_sm100a.cu
//   cuobjdump -sass bw06_tcgen05_sm100a.cubin
// One CTA of 128 threads computes D (128 x 256, fp32) = A (128 x K) * B^T
// (B stored 256 x K), bf16 inputs, K-major, 128-byte swizzle, K a multiple of 64.
//   TMA: global -> shared (mbarrier transaction count)
//   tcgen05.mma (one thread): shared -> tensor cores -> tensor memory (TMEM)
//   tcgen05.commit: MMA completion -> mbarrier
//   tcgen05.ld (4 warps, warp w reads TMEM lanes 32w..32w+31): TMEM -> registers
#include <cuda.h>
#include <cstdint>

__device__ __forceinline__ uint64_t smem_desc(uint32_t saddr) {
  // shared memory matrix descriptor (PTX ISA, "Shared memory descriptor"):
  // bits 0-13 start address >> 4, 16-29 leading byte offset >> 4 (unused for a
  // swizzled K-major operand, 1), 32-45 stride byte offset >> 4 (8 rows x 128 B
  // = 1024 B), 46-48 fixed 0b001, 61-63 swizzle mode (2 = 128-byte swizzle)
  uint64_t d = 0;
  d |= (uint64_t)((saddr & 0x3FFFF) >> 4);
  d |= (uint64_t)1 << 16;
  d |= (uint64_t)(1024 >> 4) << 32;
  d |= (uint64_t)1 << 46;
  d |= (uint64_t)2 << 61;
  return d;
}
// instruction descriptor for kind::f16: D f32 (bits 4-5 = 1), A bf16 (7-9 = 1),
// B bf16 (10-12 = 1), K-major A and B (bits 15, 16 = 0), N >> 3 (17-22), M >> 4 (24-28)
constexpr uint32_t IDESC = (1u << 4) | (1u << 7) | (1u << 10) | ((256u >> 3) << 17) |
                           ((128u >> 4) << 24);

__global__ void __launch_bounds__(128) tile_tcgen05(const __grid_constant__ CUtensorMap mapA,
                                                   const __grid_constant__ CUtensorMap mapB,
                                                   float *D, int K) {
  __shared__ __align__(1024) uint8_t sA[128 * 128];  // 128 rows x 64 bf16
  __shared__ __align__(1024) uint8_t sB[256 * 128];  // 256 rows x 64 bf16
  __shared__ __align__(8) uint64_t tma_bar, mma_bar;
  __shared__ uint32_t tmem_base;
  const int warp = threadIdx.x / 32, lane = threadIdx.x % 32;
  const uint32_t a_s = (uint32_t)__cvta_generic_to_shared(sA);
  const uint32_t b_s = (uint32_t)__cvta_generic_to_shared(sB);
  const uint32_t tb = (uint32_t)__cvta_generic_to_shared(&tma_bar);
  const uint32_t mb = (uint32_t)__cvta_generic_to_shared(&mma_bar);
  if (warp == 0) {  // one warp allocates 256 TMEM columns (128 lanes x 256 x 32 bit)
    uint32_t dst = (uint32_t)__cvta_generic_to_shared(&tmem_base);
    asm volatile("tcgen05.alloc.cta_group::1.sync.aligned.shared::cta.b32 [%0], 256;" ::"r"(dst));
    asm volatile("tcgen05.relinquish_alloc_permit.cta_group::1.sync.aligned;");
  }
  if (threadIdx.x == 0) {
    asm volatile("mbarrier.init.shared::cta.b64 [%0], 1;" ::"r"(tb));
    asm volatile("mbarrier.init.shared::cta.b64 [%0], 1;" ::"r"(mb));
    asm volatile("fence.mbarrier_init.release.cluster;");
  }
  asm volatile("tcgen05.fence::before_thread_sync;");
  __syncthreads();
  asm volatile("tcgen05.fence::after_thread_sync;");
  const uint32_t tmem = tmem_base;  // lane 0, first allocated column
  for (int kt = 0; kt < K / 64; kt++) {
    if (threadIdx.x == 0) {
      asm volatile("mbarrier.arrive.expect_tx.shared::cta.b64 _, [%0], %1;" ::"r"(tb),
                   "r"(128 * 128 + 256 * 128));
      asm volatile("cp.async.bulk.tensor.2d.shared::cluster.global.mbarrier::complete_tx::bytes"
                   " [%0], [%1, {%2, %3}], [%4];" ::"r"(a_s), "l"(&mapA), "r"(kt * 64), "r"(0),
                   "r"(tb) : "memory");
      asm volatile("cp.async.bulk.tensor.2d.shared::cluster.global.mbarrier::complete_tx::bytes"
                   " [%0], [%1, {%2, %3}], [%4];" ::"r"(b_s), "l"(&mapB), "r"(kt * 64), "r"(0),
                   "r"(tb) : "memory");
      asm volatile("{ .reg .pred p; W1: mbarrier.try_wait.parity.shared::cta.b64 p, [%0], %1;"
                   " @!p bra W1; }" ::"r"(tb), "r"(kt & 1));
      asm volatile("tcgen05.fence::after_thread_sync;");
      for (int k = 0; k < 4; k++) {  // 4 MMAs of K = 16 (32 bytes) per 64-wide tile
        uint64_t da = smem_desc(a_s + 32 * k), db = smem_desc(b_s + 32 * k);
        uint32_t acc = (kt > 0 || k > 0) ? 1 : 0;  // first MMA overwrites D
        asm volatile("{ .reg .pred p; setp.ne.b32 p, %4, 0;"
                     " tcgen05.mma.cta_group::1.kind::f16 [%0], %1, %2, %3, p; }"
                     ::"r"(tmem), "l"(da), "l"(db), "r"(IDESC), "r"(acc));
      }
      // the mbarrier fires when all MMAs issued so far have completed
      asm volatile("tcgen05.commit.cta_group::1.mbarrier::arrive::one.shared::cluster.b64 [%0];"
                   ::"r"(mb));
      asm volatile("{ .reg .pred p; W2: mbarrier.try_wait.parity.shared::cta.b64 p, [%0], %1;"
                   " @!p bra W2; }" ::"r"(mb), "r"(kt & 1));
    }
    __syncthreads();  // single-stage: the next TMA may overwrite sA / sB now
  }
  asm volatile("tcgen05.fence::after_thread_sync;");
  // epilogue: warp w owns TMEM lanes 32w..32w+31 = rows 32w..32w+31 of D
  for (int c = 0; c < 256; c += 8) {
    uint32_t r[8];
    uint32_t taddr = tmem + ((uint32_t)(warp * 32) << 16) + c;
    asm volatile("tcgen05.ld.sync.aligned.32x32b.x8.b32 {%0,%1,%2,%3,%4,%5,%6,%7}, [%8];"
                 : "=r"(r[0]), "=r"(r[1]), "=r"(r[2]), "=r"(r[3]), "=r"(r[4]), "=r"(r[5]),
                   "=r"(r[6]), "=r"(r[7])
                 : "r"(taddr));
    asm volatile("tcgen05.wait::ld.sync.aligned;");
    for (int j = 0; j < 8; j++) D[(warp * 32 + lane) * 256 + c + j] = __uint_as_float(r[j]);
  }
  asm volatile("tcgen05.fence::before_thread_sync;");
  __syncthreads();
  if (warp == 0)
    asm volatile("tcgen05.dealloc.cta_group::1.sync.aligned.b32 %0, 256;" ::"r"(tmem));
}
