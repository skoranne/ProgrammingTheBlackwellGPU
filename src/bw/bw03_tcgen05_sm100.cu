// bw03_tcgen05_sm100.cu : the life cycle of a tcgen05 MMA on datacenter Blackwell
// (sm_100a: B200 / B300).  COMPILE-ONLY: the GB10 (sm_121a) has no tensor memory and
// no tcgen05 instructions, so this kernel was never run.  The shared-memory operand
// descriptors and the instruction descriptor are kernel parameters here; CUTLASS builds
// them with UMMA::make_umma_desc and UMMA::make_instr_desc (cute/arch/mma_sm100_desc.hpp).
//
// Build: nvcc -arch=sm_100a -cubin -o bw03_tcgen05_sm100.cubin bw03_tcgen05_sm100.cu
//        cuobjdump -sass bw03_tcgen05_sm100.cubin
#include <cstdint>

__global__ void __launch_bounds__(128)
tcgen05_tile(uint64_t desc_a, uint64_t desc_b, uint32_t idesc, float* out) {
  __shared__ uint32_t tmem_base;                 // tcgen05.alloc writes the TMEM address here
  __shared__ __align__(8) uint64_t mma_done;     // mbarrier signalled by tcgen05.commit
  const int warp = threadIdx.x / 32, lane = threadIdx.x % 32;
  uint32_t bar = (uint32_t)__cvta_generic_to_shared(&mma_done);

  // 1. one warp allocates 128 TMEM columns (128 lanes x 128 x 32 bit = 64 KB)
  if (warp == 0) {
    uint32_t dst = (uint32_t)__cvta_generic_to_shared(&tmem_base);
    asm volatile("tcgen05.alloc.cta_group::1.sync.aligned.shared::cta.b32 [%0], 128;" :: "r"(dst));
    asm volatile("tcgen05.relinquish_alloc_permit.cta_group::1.sync.aligned;");
  }
  if (threadIdx.x == 0)
    asm volatile("mbarrier.init.shared::cta.b64 [%0], 1;" :: "r"(bar));
  asm volatile("tcgen05.fence::before_thread_sync;");
  __syncthreads();
  asm volatile("tcgen05.fence::after_thread_sync;");
  uint32_t taddr = tmem_base;                    // lane in bits 31..16, column in bits 15..0

  // 2. one thread issues D[tmem] = A[smem] x B[smem] (enable_input_d = 0: overwrite D)
  //    and commits: the mbarrier completes when the MMA has finished
  if (threadIdx.x == 0) {
    asm volatile("{\n\t.reg .pred p;\n\tsetp.ne.b32 p, %4, 0;\n\t"
                 "tcgen05.mma.cta_group::1.kind::f16 [%0], %1, %2, %3, p;\n\t}"
                 :: "r"(taddr), "l"(desc_a), "l"(desc_b), "r"(idesc), "r"(0));
    asm volatile("tcgen05.commit.cta_group::1.mbarrier::arrive::one.shared::cluster.b64 [%0];" :: "r"(bar));
  }

  // 3. every thread waits for phase 0 of the barrier
  asm volatile("{\n\t.reg .pred done;\n\tWAIT_%=:\n\t"
               "mbarrier.try_wait.parity.shared::cta.b64 done, [%0], 0;\n\t"
               "@!done bra WAIT_%=;\n\t}" :: "r"(bar));
  asm volatile("tcgen05.fence::after_thread_sync;");

  // 4. warp w may read TMEM lanes 32w .. 32w+31: thread i gets lane 32w+i, 8 columns
  uint32_t r[8];
  asm volatile("tcgen05.ld.sync.aligned.32x32b.x8.b32 {%0,%1,%2,%3,%4,%5,%6,%7}, [%8];"
               : "=r"(r[0]), "=r"(r[1]), "=r"(r[2]), "=r"(r[3]),
                 "=r"(r[4]), "=r"(r[5]), "=r"(r[6]), "=r"(r[7])
               : "r"(taddr + ((uint32_t)(warp * 32) << 16)));
  asm volatile("tcgen05.wait::ld.sync.aligned;");
  for (int j = 0; j < 8; ++j) out[(warp * 32 + lane) * 8 + j] = __uint_as_float(r[j]);

  // 5. free the columns (the same warp that allocated them)
  asm volatile("tcgen05.fence::before_thread_sync;");
  __syncthreads();
  if (warp == 0)
    asm volatile("tcgen05.dealloc.cta_group::1.sync.aligned.b32 %0, 128;" :: "r"(taddr));
}
