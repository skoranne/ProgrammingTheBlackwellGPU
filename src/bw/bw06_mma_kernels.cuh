// bw06_mma_kernels.cuh : tensor-core GEMM with warp-level mma.sync on the GB10
// (sm_121a).  C (fp32, row-major M x N) = A (row-major M x K) * B^T, where B is
// stored N x K ("TN" GEMM, K contiguous for both operands).
//   KIND 0: fp16 inputs, mma.sync.m16n8k16 .f16, fp32 accumulate
//   KIND 1: bf16 inputs, mma.sync.m16n8k16 .bf16, fp32 accumulate
//   KIND 2: fp8 e4m3 inputs, mma.sync.m16n8k32 .e4m3, fp32 accumulate
// One MMA step always consumes 32 bytes of K per row (16 x 16-bit or 32 x 8-bit),
// and the register fragments of the three kinds have the same byte layout, so
// the data movement code is shared; only the instruction differs.
#pragma once
#include "bw06_sgemm_kernels.cuh"  // cp_async16, cp_commit, cp_wait
#include <cuda.h>

template <int KIND> struct Elem;
template <> struct Elem<0> { using T = __half;          static constexpr int bytes = 2; };
template <> struct Elem<1> { using T = __nv_bfloat16;   static constexpr int bytes = 2; };
template <> struct Elem<2> { using T = __nv_fp8_e4m3;   static constexpr int bytes = 1; };

template <int KIND>
__device__ __forceinline__ void mma16x8(float c[4], const uint32_t a[4], const uint32_t b[2]) {
  if constexpr (KIND == 0)
    asm volatile("mma.sync.aligned.m16n8k16.row.col.f32.f16.f16.f32 "
                 "{%0,%1,%2,%3}, {%4,%5,%6,%7}, {%8,%9}, {%0,%1,%2,%3};"
                 : "+f"(c[0]), "+f"(c[1]), "+f"(c[2]), "+f"(c[3])
                 : "r"(a[0]), "r"(a[1]), "r"(a[2]), "r"(a[3]), "r"(b[0]), "r"(b[1]));
  else if constexpr (KIND == 1)
    asm volatile("mma.sync.aligned.m16n8k16.row.col.f32.bf16.bf16.f32 "
                 "{%0,%1,%2,%3}, {%4,%5,%6,%7}, {%8,%9}, {%0,%1,%2,%3};"
                 : "+f"(c[0]), "+f"(c[1]), "+f"(c[2]), "+f"(c[3])
                 : "r"(a[0]), "r"(a[1]), "r"(a[2]), "r"(a[3]), "r"(b[0]), "r"(b[1]));
  else
    asm volatile("mma.sync.aligned.m16n8k32.row.col.f32.e4m3.e4m3.f32 "
                 "{%0,%1,%2,%3}, {%4,%5,%6,%7}, {%8,%9}, {%0,%1,%2,%3};"
                 : "+f"(c[0]), "+f"(c[1]), "+f"(c[2]), "+f"(c[3])
                 : "r"(a[0]), "r"(a[1]), "r"(a[2]), "r"(a[3]), "r"(b[0]), "r"(b[1]));
}

__device__ __forceinline__ void ldsm_x4(uint32_t r[4], uint32_t saddr) {
  asm volatile("ldmatrix.sync.aligned.m8n8.x4.shared.b16 {%0,%1,%2,%3}, [%4];"
               : "=r"(r[0]), "=r"(r[1]), "=r"(r[2]), "=r"(r[3])
               : "r"(saddr));
}

// Block tile 128 x 128, 8 compute warps in a 2 (M) x 4 (N) grid, warp tile
// 64 x 32 = 4 x 4 MMA tiles of 16 x 8, i.e. 64 fp32 accumulators per thread.
constexpr int MT_BM = 128, MT_BN = 128;

// One 32-byte K step on a stage.  swz(row, chunk) returns the byte offset of a
// 16-byte chunk inside a 128-row tile; sA/sB are shared-memory byte addresses.
template <int KIND, class Swz>
__device__ __forceinline__ void warp_kstep(uint32_t sA, uint32_t sB, int s, int wm, int wn,
                                           int lane, Swz swz, float acc[4][4][4]) {
  uint32_t a[4][4], b[4][2];
#pragma unroll
  for (int mi = 0; mi < 4; mi++)  // A: rows of the m16 tile, chunk 2s / 2s+1
    ldsm_x4(a[mi], sA + swz(wm * 64 + mi * 16 + (lane & 15), 2 * s + (lane >> 4)));
#pragma unroll
  for (int np = 0; np < 2; np++) {  // B: two n8 tiles per ldmatrix.x4
    uint32_t r[4];
    ldsm_x4(r, sB + swz(wn * 32 + np * 16 + (lane & 7) + ((lane >> 4) << 3),
                        2 * s + ((lane >> 3) & 1)));
    b[2 * np][0] = r[0]; b[2 * np][1] = r[1];
    b[2 * np + 1][0] = r[2]; b[2 * np + 1][1] = r[3];
  }
#pragma unroll
  for (int mi = 0; mi < 4; mi++)
#pragma unroll
    for (int ni = 0; ni < 4; ni++) mma16x8<KIND>(acc[mi][ni], a[mi], b[ni]);
}

__device__ __forceinline__ void warp_store(float *C, int N, int row0, int col0, int wm,
                                           int wn, int lane, float acc[4][4][4]) {
  int g = lane >> 2, t = lane & 3;
#pragma unroll
  for (int mi = 0; mi < 4; mi++)
#pragma unroll
    for (int ni = 0; ni < 4; ni++) {
      int r = row0 + wm * 64 + mi * 16 + g, c = col0 + wn * 32 + ni * 8 + 2 * t;
      *(float2 *)&C[(size_t)r * N + c] = make_float2(acc[mi][ni][0], acc[mi][ni][1]);
      *(float2 *)&C[(size_t)(r + 8) * N + c] = make_float2(acc[mi][ni][2], acc[mi][ni][3]);
    }
}

// ---------------------------------------------------------------------------
// Step 4: mma.sync + ldmatrix + 4-stage cp.async pipeline.  64 bytes of K per
// row per stage (32 fp16 / 64 fp8), XOR swizzle of the four 16-byte chunks of a
// row so that the 8 row addresses of each ldmatrix hit different banks.
constexpr int CP_ROWB = 64, CP_ST = 4;
constexpr int CP_STAGE_BYTES = (MT_BM + MT_BN) * CP_ROWB;  // 16 KB
struct Swz64 {
  __device__ uint32_t operator()(int r, int c) const {
    return r * 64 + ((c ^ ((r >> 1) & 3)) << 4);
  }
};
template <int KIND>
__global__ void __launch_bounds__(256) mma_cpasync(const uint8_t *A, const uint8_t *B,
                                                  float *C, int M, int N, int K) {
  extern __shared__ __align__(128) uint8_t smem[];
  const int tid = threadIdx.x, lane = tid & 31, warp = tid >> 5;
  const int wm = warp >> 2, wn = warp & 3;
  const int row0 = blockIdx.y * MT_BM, col0 = blockIdx.x * MT_BN;
  const size_t KB = (size_t)K * Elem<KIND>::bytes;  // bytes per row
  const uint32_t s0 = (uint32_t)__cvta_generic_to_shared(smem);
  Swz64 swz;
  auto load = [&](int st, int kt) {
    uint8_t *sa = smem + st * CP_STAGE_BYTES, *sb = sa + MT_BM * CP_ROWB;
#pragma unroll
    for (int i = 0; i < 2; i++) {  // 512 chunks of A and 512 of B per stage
      int idx = tid + i * 256, r = idx >> 2, c = idx & 3;
      size_t go = (size_t)kt * CP_ROWB + c * 16;
      cp_async16(sa + swz(r, c), A + (row0 + r) * KB + go);
      cp_async16(sb + swz(r, c), B + (col0 + r) * KB + go);
    }
  };
  const int KT = (int)(KB / CP_ROWB);
  for (int s = 0; s < CP_ST - 1; s++) {
    if (s < KT) load(s, s);
    cp_commit();
  }
  float acc[4][4][4] = {};
  for (int kt = 0; kt < KT; kt++) {
    cp_wait<CP_ST - 2>();
    __syncthreads();
    int nk = kt + CP_ST - 1;
    if (nk < KT) load(nk % CP_ST, nk);
    cp_commit();
    uint32_t sA = s0 + (kt % CP_ST) * CP_STAGE_BYTES, sB = sA + MT_BM * CP_ROWB;
#pragma unroll
    for (int s = 0; s < CP_ROWB / 32; s++) warp_kstep<KIND>(sA, sB, s, wm, wn, lane, swz, acc);
  }
  warp_store(C, N, row0, col0, wm, wn, lane, acc);
}

// ---------------------------------------------------------------------------
// Step 5: TMA (cp.async.bulk.tensor) + mbarrier pipeline + warp specialization.
// 128 bytes of K per row per stage (64 fp16 / 128 fp8), the tile written by the
// TMA unit in the 128-byte swizzle (16-byte chunk c of row r lands at chunk
// c ^ (r % 8)), 3 stages = 96 KB.  Warps 0-7 compute, warp 8 is the producer:
// one of its threads issues the TMA copies.  full[s]: TMA -> consumers
// (transaction count), empty[s]: consumers -> producer (8 arrivals).
constexpr int TM_ROWB = 128, TM_ST = 3;
constexpr int TM_STAGE_BYTES = (MT_BM + MT_BN) * TM_ROWB;  // 32 KB
constexpr int TM_SMEM = TM_ST * TM_STAGE_BYTES + 1024;     // + alignment slack
struct Swz128 {
  __device__ uint32_t operator()(int r, int c) const { return r * 128 + ((c ^ (r & 7)) << 4); }
};
__device__ __forceinline__ void mbar_init(uint32_t bar, int count) {
  asm volatile("mbarrier.init.shared::cta.b64 [%0], %1;" ::"r"(bar), "r"(count));
}
__device__ __forceinline__ void mbar_wait(uint32_t bar, int parity) {
  asm volatile("{ .reg .pred p; WAIT_%=: mbarrier.try_wait.parity.shared::cta.b64 p, [%0], %1;"
               " @!p bra WAIT_%=; }" ::"r"(bar), "r"(parity) : "memory");
}
__device__ __forceinline__ void mbar_arrive(uint32_t bar) {
  asm volatile("mbarrier.arrive.shared::cta.b64 _, [%0];" ::"r"(bar) : "memory");
}
__device__ __forceinline__ void mbar_expect_tx(uint32_t bar, int bytes) {
  asm volatile("mbarrier.arrive.expect_tx.shared::cta.b64 _, [%0], %1;" ::"r"(bar), "r"(bytes)
               : "memory");
}
__device__ __forceinline__ void tma_load_2d(uint32_t dst, const CUtensorMap *map, int x, int y,
                                            uint32_t bar) {
  asm volatile("cp.async.bulk.tensor.2d.shared::cluster.global.mbarrier::complete_tx::bytes"
               " [%0], [%1, {%2, %3}], [%4];" ::"r"(dst), "l"(map), "r"(x), "r"(y), "r"(bar)
               : "memory");
}

template <int KIND, bool SWZ = false>
__global__ void __launch_bounds__(288) mma_tma(const __grid_constant__ CUtensorMap mapA,
                                              const __grid_constant__ CUtensorMap mapB,
                                              float *C, int M, int N, int K) {
  extern __shared__ uint8_t smem_raw[];
  __shared__ __align__(8) uint64_t full[TM_ST], empty[TM_ST];
  const int tid = threadIdx.x, lane = tid & 31, warp = tid >> 5;
  int bm, bn;
  tile_coords<SWZ>(bm, bn);
  const int row0 = bm * MT_BM, col0 = bn * MT_BN;
  const uint32_t s0 = ((uint32_t)__cvta_generic_to_shared(smem_raw) + 1023) & ~1023u;
  const uint32_t fb = (uint32_t)__cvta_generic_to_shared(full);
  const uint32_t eb = (uint32_t)__cvta_generic_to_shared(empty);
  const int KT = K * Elem<KIND>::bytes / TM_ROWB;
  constexpr int KEL = TM_ROWB / Elem<KIND>::bytes;  // elements of K per stage
  if (tid == 0) {
    for (int s = 0; s < TM_ST; s++) {
      mbar_init(fb + 8 * s, 1);
      mbar_init(eb + 8 * s, 8);
    }
    asm volatile("fence.mbarrier_init.release.cluster;" ::: "memory");
  }
  __syncthreads();
  if (warp == 8) {  // ---------------- producer warp
    if (lane == 0) {
      for (int kt = 0; kt < KT; kt++) {
        int s = kt % TM_ST;
        if (kt >= TM_ST) mbar_wait(eb + 8 * s, ((kt / TM_ST) + 1) & 1);
        uint32_t sA = s0 + s * TM_STAGE_BYTES, sB = sA + MT_BM * TM_ROWB;
        mbar_expect_tx(fb + 8 * s, TM_STAGE_BYTES);
        tma_load_2d(sA, &mapA, kt * KEL, row0, fb + 8 * s);
        tma_load_2d(sB, &mapB, kt * KEL, col0, fb + 8 * s);
      }
    }
    return;
  }
  // ------------------------------------ 8 consumer warps
  const int wm = warp >> 2, wn = warp & 3;
  Swz128 swz;
  float acc[4][4][4] = {};
  for (int kt = 0; kt < KT; kt++) {
    int s = kt % TM_ST;
    mbar_wait(fb + 8 * s, (kt / TM_ST) & 1);
    uint32_t sA = s0 + s * TM_STAGE_BYTES, sB = sA + MT_BM * TM_ROWB;
#pragma unroll
    for (int ks = 0; ks < TM_ROWB / 32; ks++) warp_kstep<KIND>(sA, sB, ks, wm, wn, lane, swz, acc);
    __syncwarp();
    if (lane == 0) mbar_arrive(eb + 8 * s);
  }
  warp_store(C, N, row0, col0, wm, wn, lane, acc);
}

// ---------------------------------------------------------------------------
// Step 5b: step 5 in a cluster of two CTAs along N.  Both CTAs need the same
// 128 x 128-byte tile of A; each loads one half (64 rows) with a multicast TMA
// that writes it into the shared memory of both CTAs and signals both full[s]
// barriers, so A is read from L2 once per pair instead of twice.  A stage may
// be refilled only when the consumers of BOTH CTAs have released it: every
// consumer warp arrives on the empty[s] barrier of its own CTA and of the peer
// (16 arrivals), through the shared::cluster address of the peer's barrier.
__device__ __forceinline__ uint32_t cluster_rank() {
  uint32_t r;
  asm volatile("mov.u32 %0, %%cluster_ctarank;" : "=r"(r));
  return r;
}
__device__ __forceinline__ void cluster_sync_all() {
  asm volatile("barrier.cluster.arrive.release; barrier.cluster.wait.acquire;"
               ::: "memory");
}
__device__ __forceinline__ void mbar_arrive_cluster(uint32_t bar, uint32_t cta) {
  asm volatile("{ .reg .b32 ra; mapa.shared::cluster.u32 ra, %0, %1;"
               " mbarrier.arrive.release.cluster.shared::cluster.b64 _, [ra]; }" ::"r"(bar), "r"(cta)
               : "memory");
}
__device__ __forceinline__ void tma_load_2d_mc(uint32_t dst, const CUtensorMap *map, int x, int y,
                                               uint32_t bar, uint16_t mask) {
  asm volatile("cp.async.bulk.tensor.2d.shared::cluster.global.mbarrier::complete_tx::bytes"
               ".multicast::cluster [%0], [%1, {%2, %3}], [%4], %5;" ::"r"(dst), "l"(map), "r"(x),
               "r"(y), "r"(bar), "h"(mask)
               : "memory");
}
template <int KIND, bool MC = true>
__global__ void __cluster_dims__(2, 1, 1) __launch_bounds__(288)
    mma_tma_mc(const __grid_constant__ CUtensorMap mapAhalf, const __grid_constant__ CUtensorMap mapB,
               float *C, int M, int N, int K) {
  extern __shared__ uint8_t smem_raw[];
  __shared__ __align__(8) uint64_t full[TM_ST], empty[TM_ST];
  const int tid = threadIdx.x, lane = tid & 31, warp = tid >> 5;
  const uint32_t rank = cluster_rank(), peer = rank ^ 1;
  const int row0 = blockIdx.y * MT_BM, col0 = blockIdx.x * MT_BN;
  const uint32_t s0 = ((uint32_t)__cvta_generic_to_shared(smem_raw) + 1023) & ~1023u;
  const uint32_t fb = (uint32_t)__cvta_generic_to_shared(full);
  const uint32_t eb = (uint32_t)__cvta_generic_to_shared(empty);
  const int KT = K * Elem<KIND>::bytes / TM_ROWB;
  constexpr int KEL = TM_ROWB / Elem<KIND>::bytes;
  if (tid == 0) {
    for (int s = 0; s < TM_ST; s++) {
      mbar_init(fb + 8 * s, 1);
      mbar_init(eb + 8 * s, 16);
    }
    asm volatile("fence.mbarrier_init.release.cluster;" ::: "memory");
  }
  cluster_sync_all();  // both CTAs' barriers exist before anyone signals them
  if (warp == 8) {
    if (lane == 0) {
      for (int kt = 0; kt < KT; kt++) {
        int s = kt % TM_ST;
        if (kt >= TM_ST) mbar_wait(eb + 8 * s, ((kt / TM_ST) + 1) & 1);
        uint32_t sA = s0 + s * TM_STAGE_BYTES, sB = sA + MT_BM * TM_ROWB;
        mbar_expect_tx(fb + 8 * s, TM_STAGE_BYTES);  // 2 halves of A + B
        if constexpr (MC) {
          tma_load_2d_mc(sA + rank * (MT_BM / 2) * TM_ROWB, &mapAhalf, kt * KEL,
                         row0 + rank * (MT_BM / 2), fb + 8 * s, (uint16_t)0x3);
        } else {  // control experiment: same cluster protocol, no multicast
          tma_load_2d(sA, &mapAhalf, kt * KEL, row0, fb + 8 * s);
          tma_load_2d(sA + (MT_BM / 2) * TM_ROWB, &mapAhalf, kt * KEL, row0 + MT_BM / 2, fb + 8 * s);
        }
        tma_load_2d(sB, &mapB, kt * KEL, col0, fb + 8 * s);
      }
    }
  } else {
    const int wm = warp >> 2, wn = warp & 3;
    Swz128 swz;
    float acc[4][4][4] = {};
    for (int kt = 0; kt < KT; kt++) {
      int s = kt % TM_ST;
      mbar_wait(fb + 8 * s, (kt / TM_ST) & 1);
      uint32_t sA = s0 + s * TM_STAGE_BYTES, sB = sA + MT_BM * TM_ROWB;
#pragma unroll
      for (int ks = 0; ks < TM_ROWB / 32; ks++) warp_kstep<KIND>(sA, sB, ks, wm, wn, lane, swz, acc);
      __syncwarp();
      if (lane == 0) {
        mbar_arrive(eb + 8 * s);
        mbar_arrive_cluster(eb + 8 * s, peer);
      }
    }
    warp_store(C, N, row0, col0, wm, wn, lane, acc);
  }
  __syncwarp();
  cluster_sync_all();  // no CTA leaves while its peer may still signal it
}

// Host: 2-D tensor map of a row-major rows x K matrix (K contiguous), box
// box_rows rows x 128 bytes, 128-byte swizzle.
static CUtensorMap make_map(const void *ptr, int rows, int K, int KIND, int box_rows = MT_BM) {
  CUtensorMap m;
  CUtensorMapDataType dt = KIND == 0   ? CU_TENSOR_MAP_DATA_TYPE_FLOAT16
                           : KIND == 1 ? CU_TENSOR_MAP_DATA_TYPE_BFLOAT16
                                       : CU_TENSOR_MAP_DATA_TYPE_UINT8;
  int eb = KIND == 2 ? 1 : 2;
  cuuint64_t dims[2] = {(cuuint64_t)K, (cuuint64_t)rows};
  cuuint64_t strides[1] = {(cuuint64_t)K * eb};
  cuuint32_t box[2] = {(cuuint32_t)(TM_ROWB / eb), (cuuint32_t)box_rows};
  cuuint32_t es[2] = {1, 1};
  CUresult r = cuTensorMapEncodeTiled(&m, dt, 2, const_cast<void *>(ptr), dims, strides, box, es,
                                      CU_TENSOR_MAP_INTERLEAVE_NONE, CU_TENSOR_MAP_SWIZZLE_128B,
                                      CU_TENSOR_MAP_L2_PROMOTION_L2_256B,
                                      CU_TENSOR_MAP_FLOAT_OOB_FILL_NONE);
  if (r != CUDA_SUCCESS) {
    fprintf(stderr, "cuTensorMapEncodeTiled failed: %d\n", (int)r);
    exit(4);
  }
  return m;
}
