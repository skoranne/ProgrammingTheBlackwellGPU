// bw02_tma_copy.cu : 2-D tile copy and transpose of an N x N float matrix
// with plain loads, cp.async (Ampere style) and TMA (cp.async.bulk.tensor),
// the TMA transpose with and without the 128-byte swizzle.
// Usage: bw02_tma_copy [N] [reps]      (N multiple of 64; default 8192, 10)
#include "bw02_common.h"
#include <vector>
#include <cstring>

constexpr int T = 32;   // tile edge for the 32 x 32 kernels

// ---- reference: grid-stride float4 copy -----------------------------------
__global__ void copy_vec4(const float4 *__restrict__ in, float4 *__restrict__ out, size_t n4) {
  for (size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; i < n4;
       i += (size_t)gridDim.x * blockDim.x)
    out[i] = in[i];
}
// ---- plain loads, one 32x32 tile per block, block (32,8) ------------------
__global__ void copy_tile_ld(const float *__restrict__ in, float *__restrict__ out, int N) {
  int x = blockIdx.x * T + threadIdx.x, y0 = blockIdx.y * T;
#pragma unroll
  for (int j = threadIdx.y; j < T; j += 8) out[(size_t)(y0 + j) * N + x] = in[(size_t)(y0 + j) * N + x];
}
__global__ void transpose_ld(const float *__restrict__ in, float *__restrict__ out, int N) {
  __shared__ float s[T][T + 1];                       // padding: conflict-free columns
  int x = blockIdx.x * T + threadIdx.x, y0 = blockIdx.y * T;
#pragma unroll
  for (int j = threadIdx.y; j < T; j += 8) s[j][threadIdx.x] = in[(size_t)(y0 + j) * N + x];
  __syncthreads();
  int ox = blockIdx.y * T + threadIdx.x, oy0 = blockIdx.x * T;
#pragma unroll
  for (int j = threadIdx.y; j < T; j += 8) out[(size_t)(oy0 + j) * N + ox] = s[threadIdx.x][j];
}
// ---- cp.async (sm_80+): global -> shared without registers ---------------
__device__ __forceinline__ void cp_async4(void *dst, const void *src) {
  asm volatile("cp.async.ca.shared.global [%0], [%1], 4;" ::"r"(sa(dst)), "l"(src) : "memory");
}
__device__ __forceinline__ void cp_async16(void *dst, const void *src) {
  asm volatile("cp.async.cg.shared.global [%0], [%1], 16;" ::"r"(sa(dst)), "l"(src) : "memory");
}
__device__ __forceinline__ void cp_async_wait_all() {
  asm volatile("cp.async.commit_group;\ncp.async.wait_group 0;" ::: "memory");
}
// copy: 256 threads, each moves one 16-byte chunk of the 4 KB tile
__global__ void copy_tile_cpasync(const float *__restrict__ in, float *__restrict__ out, int N) {
  __shared__ alignas(16) float s[T * T];
  int t = threadIdx.x, r = t / 8, c = (t % 8) * 4;
  size_t g = (size_t)(blockIdx.y * T + r) * N + blockIdx.x * T + c;
  cp_async16(&s[r * T + c], &in[g]);
  cp_async_wait_all();
  __syncthreads();
  *(float4 *)&out[g] = *(float4 *)&s[r * T + c];
}
// transpose: 4-byte cp.async into the padded tile, block (32,8)
__global__ void transpose_cpasync(const float *__restrict__ in, float *__restrict__ out, int N) {
  __shared__ float s[T][T + 1];
  int x = blockIdx.x * T + threadIdx.x, y0 = blockIdx.y * T;
#pragma unroll
  for (int j = threadIdx.y; j < T; j += 8) cp_async4(&s[j][threadIdx.x], &in[(size_t)(y0 + j) * N + x]);
  cp_async_wait_all();
  __syncthreads();
  int ox = blockIdx.y * T + threadIdx.x, oy0 = blockIdx.x * T;
#pragma unroll
  for (int j = threadIdx.y; j < T; j += 8) out[(size_t)(oy0 + j) * N + ox] = s[threadIdx.x][j];
}
// ---- TMA copy: one thread loads a box and stores it back ------------------
template <int BR, int BC>
__global__ void copy_tile_tma(const __grid_constant__ CUtensorMap min,
                              const __grid_constant__ CUtensorMap mout) {
  __shared__ alignas(1024) float s[BR * BC];
  __shared__ alignas(8) uint64_t bar;
  if (threadIdx.x == 0) {
    mbar_init(&bar, 1);
    mbar_fence_init();
    mbar_expect_tx(&bar, BR * BC * 4);
    tma_load_2d(s, &min, blockIdx.x * BC, blockIdx.y * BR, &bar);
    mbar_wait(&bar, 0);
    // the TMA store reads what the TMA load wrote: both are async proxy
    tma_store_2d(&mout, blockIdx.x * BC, blockIdx.y * BR, s);
    bulk_commit();
    bulk_wait_read0();   // shared memory must stay valid until the store has read it
  }
}
// ---- TMA transpose: TMA load, transpose through shared memory, TMA store --
// element (r,c) of a 32x32 float tile; with SWZ the 16-byte chunk index is
// XORed with r mod 8, which is what CU_TENSOR_MAP_SWIZZLE_128B does
template <bool SWZ> __device__ __forceinline__ int idx(int r, int c) {
  return SWZ ? r * T + ((((c >> 2) ^ (r & 7))) << 2) + (c & 3) : r * T + c;
}
template <bool SWZ>
__global__ void transpose_tma(const __grid_constant__ CUtensorMap min,
                              const __grid_constant__ CUtensorMap mout) {
  __shared__ alignas(1024) float sin_[T * T];
  __shared__ alignas(1024) float sout[T * T];
  __shared__ alignas(8) uint64_t bar;
  int tid = threadIdx.y * 32 + threadIdx.x;
  if (tid == 0) {
    mbar_init(&bar, 1);
    mbar_fence_init();
    mbar_expect_tx(&bar, T * T * 4);
    tma_load_2d(sin_, &min, blockIdx.x * T, blockIdx.y * T, &bar);
  }
  __syncthreads();                // barrier initialised before anyone waits
  mbar_wait(&bar, 0);
#pragma unroll
  for (int j = threadIdx.y; j < T; j += 8)        // warp reads a row, writes a column
    sout[idx<SWZ>(threadIdx.x, j)] = sin_[idx<SWZ>(j, threadIdx.x)];
  fence_async_smem();             // generic-proxy writes -> visible to the TMA store
  __syncthreads();
  if (tid == 0) {
    tma_store_2d(&mout, blockIdx.y * T, blockIdx.x * T, sout);
    bulk_commit();
    bulk_wait_read0();
  }
}

static double gbs(size_t bytes, float ms) { return bytes / (ms * 1e6); }

int main(int argc, char **argv) {
  int N = argc > 1 ? atoi(argv[1]) : 8192;
  int reps = argc > 2 ? atoi(argv[2]) : 10;
  if (N % 64) { fprintf(stderr, "N must be a multiple of 64\n"); return 1; }
  CK(cudaFree(0));
  cudaDeviceProp p; CK(cudaGetDeviceProperties(&p, 0));
  printf("device %s cc %d.%d SMs %d  N=%d (%.0f MiB per matrix) reps=%d\n", p.name, p.major,
         p.minor, p.multiProcessorCount, N, N * (double)N * 4 / 1048576, reps);
  size_t n = (size_t)N * N, bytes = n * 4;
  std::vector<float> h(n), r(n);
  for (size_t i = 0; i < n; i++) h[i] = (float)((i * 2654435761u) % 1000003u);
  float *din, *dout;
  CK(cudaMalloc(&din, bytes)); CK(cudaMalloc(&dout, bytes));
  CK(cudaMemcpy(din, h.data(), bytes, cudaMemcpyHostToDevice));

  CUtensorMap in32 = make_map_2d(din, N, N, 32, 32, CU_TENSOR_MAP_SWIZZLE_NONE);
  CUtensorMap out32 = make_map_2d(dout, N, N, 32, 32, CU_TENSOR_MAP_SWIZZLE_NONE);
  CUtensorMap in32s = make_map_2d(din, N, N, 32, 32, CU_TENSOR_MAP_SWIZZLE_128B);
  CUtensorMap out32s = make_map_2d(dout, N, N, 32, 32, CU_TENSOR_MAP_SWIZZLE_128B);
  CUtensorMap in64 = make_map_2d(din, N, N, 64, 64, CU_TENSOR_MAP_SWIZZLE_NONE);
  CUtensorMap out64 = make_map_2d(dout, N, N, 64, 64, CU_TENSOR_MAP_SWIZZLE_NONE);
  CUtensorMap in128 = make_map_2d(din, N, N, 32, 128, CU_TENSOR_MAP_SWIZZLE_NONE);
  CUtensorMap out128 = make_map_2d(dout, N, N, 32, 128, CU_TENSOR_MAP_SWIZZLE_NONE);

  dim3 g32(N / T, N / T), b328(32, 8);
  auto check = [&](const char *name, bool transposed) {
    CK(cudaMemcpy(r.data(), dout, bytes, cudaMemcpyDeviceToHost));
    size_t bad = 0;
    for (size_t y = 0; y < (size_t)N; y++)
      for (size_t x = 0; x < (size_t)N; x++) {
        float want = transposed ? h[x * N + y] : h[y * N + x];
        if (r[y * N + x] != want && bad++ < 3)
          fprintf(stderr, "  %s mismatch at (%zu,%zu): %g vs %g\n", name, y, x, r[y * N + x], want);
      }
    return bad;
  };
  Timer tm;
  auto run = [&](const char *name, bool transposed, auto launch) {
    CK(cudaMemset(dout, 0, bytes));
    launch(); CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
    size_t bad = check(name, transposed);
    float best = 1e30f;
    for (int i = 0; i < reps; i++) { tm.start(); launch(); float ms = tm.stop(); if (ms < best) best = ms; }
    CK(cudaGetLastError());
    printf("%-28s %9.3f ms  %7.1f GB/s  %s\n", name, best, gbs(2 * bytes, best),
           bad ? "WRONG" : "ok");
  };
  run("copy_vec4 (reference)", false, [&] { copy_vec4<<<p.multiProcessorCount * 16, 256>>>((float4 *)din, (float4 *)dout, n / 4); });
  run("copy_tile_ld 32x32", false, [&] { copy_tile_ld<<<g32, b328>>>(din, dout, N); });
  run("copy_tile_cpasync 32x32", false, [&] { copy_tile_cpasync<<<g32, 256>>>(din, dout, N); });
  run("copy_tile_tma 32x32", false, [&] { copy_tile_tma<32, 32><<<g32, 32>>>(in32, out32); });
  run("copy_tile_tma 32x128", false, [&] { copy_tile_tma<32, 128><<<dim3(N / 128, N / 32), 32>>>(in128, out128); });
  run("copy_tile_tma 64x64", false, [&] { copy_tile_tma<64, 64><<<dim3(N / 64, N / 64), 32>>>(in64, out64); });
  run("transpose_ld (pad 33)", true, [&] { transpose_ld<<<g32, b328>>>(din, dout, N); });
  run("transpose_cpasync (pad 33)", true, [&] { transpose_cpasync<<<g32, b328>>>(din, dout, N); });
  run("transpose_tma no swizzle", true, [&] { transpose_tma<false><<<g32, b328>>>(in32, out32); });
  run("transpose_tma swizzle 128B", true, [&] { transpose_tma<true><<<g32, b328>>>(in32s, out32s); });
  CK(cudaFree(din)); CK(cudaFree(dout));
  return 0;
}
