// bw01_chip_probe.cu : what the GB10 reports about itself, and three small
// measurements for the chapter "The Blackwell Chip, Block by Block".
//
//   ./bw01_chip_probe attrs            device attributes, occupancy limits,
//                                      cluster occupancy for cluster sizes 1..16
//   ./bw01_chip_probe clusters         which SMs the blocks of each cluster ran on
//   ./bw01_chip_probe tput [iters]     instructions per clock per SM for FFMA, IMAD,
//                                      IADD, FFMA+IMAD mixed, HFMA2, DFMA, MUFU.EX2
//   ./bw01_chip_probe chase [steps]    pointer-chase latency in clocks vs footprint
//
// Build: nvcc -O3 -arch=sm_121a -o bw01_chip_probe bw01_chip_probe.cu
// Every CUDA call is checked; footprints stay below 1 GB.
#include <cuda_runtime.h>
#include <cuda_fp16.h>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <vector>
#include <map>
#include <set>
#include <algorithm>

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { \
  fprintf(stderr, "CUDA error %s at %s:%d: %s\n", #x, __FILE__, __LINE__, \
  cudaGetErrorString(e_)); exit(1); } } while (0)

__device__ __forceinline__ unsigned smid() {
  unsigned r; asm volatile("mov.u32 %0, %%smid;" : "=r"(r)); return r; }
__device__ __forceinline__ unsigned nsmid() {
  unsigned r; asm volatile("mov.u32 %0, %%nsmid;" : "=r"(r)); return r; }

// ---------------------------------------------------------------- attrs
__global__ void big_smem_kernel(unsigned *out) {
  extern __shared__ unsigned s[];
  s[threadIdx.x] = threadIdx.x;
  __syncthreads();
  if (out) out[blockIdx.x] = s[0];
}

static void attrs() {
  int dev = 0; cudaDeviceProp p; CK(cudaGetDeviceProperties(&p, dev));
  printf("name                          %s\n", p.name);
  printf("compute capability            %d.%d\n", p.major, p.minor);
  struct { const char *n; cudaDeviceAttr a; } A[] = {
    {"multiProcessorCount", cudaDevAttrMultiProcessorCount},
    {"clockRate (kHz)", cudaDevAttrClockRate},
    {"memoryClockRate (kHz)", cudaDevAttrMemoryClockRate},
    {"globalMemoryBusWidth (bit)", cudaDevAttrGlobalMemoryBusWidth},
    {"l2CacheSize (B)", cudaDevAttrL2CacheSize},
    {"maxPersistingL2CacheSize (B)", cudaDevAttrMaxPersistingL2CacheSize},
    {"maxThreadsPerMultiProcessor", cudaDevAttrMaxThreadsPerMultiProcessor},
    {"maxBlocksPerMultiprocessor", cudaDevAttrMaxBlocksPerMultiprocessor},
    {"maxRegistersPerMultiprocessor", cudaDevAttrMaxRegistersPerMultiprocessor},
    {"maxRegistersPerBlock", cudaDevAttrMaxRegistersPerBlock},
    {"maxSharedMemoryPerMultiprocessor", cudaDevAttrMaxSharedMemoryPerMultiprocessor},
    {"maxSharedMemoryPerBlock", cudaDevAttrMaxSharedMemoryPerBlock},
    {"maxSharedMemoryPerBlockOptin", cudaDevAttrMaxSharedMemoryPerBlockOptin},
    {"reservedSharedMemoryPerBlock", cudaDevAttrReservedSharedMemoryPerBlock},
    {"warpSize", cudaDevAttrWarpSize},
    {"integrated", cudaDevAttrIntegrated},
    {"pageableMemoryAccess", cudaDevAttrPageableMemoryAccess},
    {"pageableMemoryAccessUsesHostPageTables", cudaDevAttrPageableMemoryAccessUsesHostPageTables},
    {"concurrentManagedAccess", cudaDevAttrConcurrentManagedAccess},
    {"directManagedMemAccessFromHost", cudaDevAttrDirectManagedMemAccessFromHost},
    {"hostNativeAtomicSupported", cudaDevAttrHostNativeAtomicSupported},
    {"clusterLaunch", cudaDevAttrClusterLaunch},
    {"asyncEngineCount", cudaDevAttrAsyncEngineCount},
    {"singleToDoublePrecisionPerfRatio", cudaDevAttrSingleToDoublePrecisionPerfRatio},
    {"eccEnabled", cudaDevAttrEccEnabled},
    {"computePreemptionSupported", cudaDevAttrComputePreemptionSupported},
    {"memoryPoolsSupported", cudaDevAttrMemoryPoolsSupported},
  };
  for (auto &x : A) {
    int v = 0; cudaError_t e = cudaDeviceGetAttribute(&v, x.a, dev);
    if (e == cudaSuccess) printf("%-30s%d\n", x.n, v);
    else { printf("%-30s(error %s)\n", x.n, cudaGetErrorString(e)); cudaGetLastError(); }
  }
  // One block per SM: request more than half of the shared memory of an SM.
  int smemPerSM = 0, optin = 0;
  CK(cudaDeviceGetAttribute(&smemPerSM, cudaDevAttrMaxSharedMemoryPerMultiprocessor, dev));
  CK(cudaDeviceGetAttribute(&optin, cudaDevAttrMaxSharedMemoryPerBlockOptin, dev));
  size_t smem = (size_t)optin;          // largest block: one per SM
  CK(cudaFuncSetAttribute(big_smem_kernel, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem));
  CK(cudaFuncSetAttribute(big_smem_kernel, cudaFuncAttributeNonPortableClusterSizeAllowed, 1));
  int nb = 0;
  CK(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&nb, big_smem_kernel, 128, smem));
  printf("blocks/SM with %zu B shared     %d\n", smem, nb);
  printf("cluster occupancy (128 threads, %zu B shared per block, 1 block per SM):\n", smem);
  printf("  size  maxActiveClusters  blocksResident\n");
  for (int c = 1; c <= 16; ++c) {
    cudaLaunchConfig_t cfg = {};
    cfg.gridDim = dim3(c * 64, 1, 1); cfg.blockDim = dim3(128, 1, 1);
    cfg.dynamicSmemBytes = smem;
    cudaLaunchAttribute at[1]; at[0].id = cudaLaunchAttributeClusterDimension;
    at[0].val.clusterDim.x = c; at[0].val.clusterDim.y = 1; at[0].val.clusterDim.z = 1;
    cfg.attrs = at; cfg.numAttrs = 1;
    int n = 0; cudaError_t e = cudaOccupancyMaxActiveClusters(&n, big_smem_kernel, &cfg);
    if (e == cudaSuccess) printf("  %4d  %17d  %14d\n", c, n, n * c);
    else { printf("  %4d  error: %s\n", c, cudaGetErrorString(e)); cudaGetLastError(); }
  }
}

// ---------------------------------------------------------------- clusters
__global__ void where_kernel(unsigned *out) {
  extern __shared__ unsigned s[];
  s[threadIdx.x] = threadIdx.x; __syncthreads();
  if (threadIdx.x == 0) {
    unsigned cid, crank;
    asm volatile("mov.u32 %0, %%clusterid.x;" : "=r"(cid));
    asm volatile("mov.u32 %0, %%cluster_ctarank;" : "=r"(crank));
    out[3 * blockIdx.x + 0] = cid; out[3 * blockIdx.x + 1] = crank;
    out[3 * blockIdx.x + 2] = smid();
    // keep the block alive briefly so that all clusters are co-resident
    long long t0 = clock64(); while (clock64() - t0 < 2000000) { }
  }
}

static void clusters() {
  int optin = 0; CK(cudaDeviceGetAttribute(&optin, cudaDevAttrMaxSharedMemoryPerBlockOptin, 0));
  size_t smem = optin;
  CK(cudaFuncSetAttribute(where_kernel, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem));
  CK(cudaFuncSetAttribute(where_kernel, cudaFuncAttributeNonPortableClusterSizeAllowed, 1));
  for (int c : {2, 4, 8, 16}) {
    cudaLaunchConfig_t cfg = {};
    cfg.blockDim = dim3(128, 1, 1); cfg.dynamicSmemBytes = smem;
    cudaLaunchAttribute at[1]; at[0].id = cudaLaunchAttributeClusterDimension;
    at[0].val.clusterDim.x = c; at[0].val.clusterDim.y = 1; at[0].val.clusterDim.z = 1;
    cfg.attrs = at; cfg.numAttrs = 1;
    cfg.gridDim = dim3(c, 1, 1);
    int n = 0; cudaError_t e = cudaOccupancyMaxActiveClusters(&n, where_kernel, &cfg);
    if (e != cudaSuccess || n == 0) { printf("cluster size %d: not launchable (%s)\n", c,
        e == cudaSuccess ? "0 clusters" : cudaGetErrorString(e)); cudaGetLastError(); continue; }
    int nblk = n * c; cfg.gridDim = dim3(nblk, 1, 1);
    unsigned *d; CK(cudaMalloc(&d, 3 * nblk * sizeof(unsigned)));
    CK(cudaLaunchKernelEx(&cfg, where_kernel, d));
    CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
    std::vector<unsigned> h(3 * nblk);
    CK(cudaMemcpy(h.data(), d, h.size() * sizeof(unsigned), cudaMemcpyDeviceToHost));
    CK(cudaFree(d));
    std::map<unsigned, std::vector<unsigned>> m;
    for (int b = 0; b < nblk; ++b) m[b / c].push_back(h[3 * b + 2]);
    printf("cluster size %d: %d clusters co-resident\n", c, n);
    for (auto &kv : m) { auto v = kv.second; std::sort(v.begin(), v.end());
      printf("  cluster %2u: SMs", kv.first); for (unsigned s : v) printf(" %2u", s); printf("\n"); }
  }
}

// ---------------------------------------------------------------- tput
// Each thread runs 8 independent dependency chains so that latency is hidden.
// Thread 0 of every block records its SM and the SM clock at start and end.
struct Rec { unsigned sm; unsigned pad; long long t0, t1; };

#define CHAINS 8
template <int OP>
__global__ void tput_kernel(int iters, float *sinkf, Rec *rec) {
  __syncthreads();
  long long t0 = clock64();
  float f[CHAINS]; int i[CHAINS], j[CHAINS]; double d[CHAINS]; __half2 h[CHAINS];
  float fa = 1.0001f + threadIdx.x * 1e-9f, fb = 0.9999f;
  int ib = 7;
  #pragma unroll
  for (int k = 0; k < CHAINS; ++k) { f[k] = k * 0.5f + threadIdx.x; i[k] = k + threadIdx.x; j[k] = 2 * k + threadIdx.x;
    d[k] = k + threadIdx.x * 0.25; h[k] = __floats2half2_rn(k * 0.1f, 0.3f); }
  __half2 ha = __floats2half2_rn(1.0001f, 0.999f), hb = __floats2half2_rn(0.0001f, 0.0002f);
  double da = 1.0000001, db = 1e-9;
  for (int it = 0; it < iters; ++it) {
    #pragma unroll
    for (int u = 0; u < 4; ++u) {
      #pragma unroll
      for (int k = 0; k < CHAINS; ++k) {
        if (OP == 0) f[k] = fmaf(f[k], fa, fb);                        // FFMA
        if (OP == 1) i[k] = i[k] * i[k] + ib;                          // IMAD (not foldable)
        if (OP == 2) i[k] = i[k] + i[(k + 1) % CHAINS];                // IADD3 with one zero input
        if (OP == 3) { f[k] = fmaf(f[k], fa, fb); i[k] = i[k] * i[k] + ib; }  // mixed
        if (OP == 4) h[k] = __hfma2(h[k], ha, hb);                     // HFMA2
        if (OP == 5) d[k] = fma(d[k], da, db);                         // DFMA
        if (OP == 6) { asm volatile("ex2.approx.ftz.f32 %0, %0;" : "+f"(f[k])); } // MUFU.EX2
        if (OP == 7) { i[k] = i[k] * i[k] + ib; j[k] = j[k] + j[(k + 1) % CHAINS]; } // IMAD+IADD3
        if (OP == 8) { f[k] = fmaf(f[k], fa, fb); j[k] = j[k] + j[(k + 1) % CHAINS]; } // FFMA+IADD3
      }
    }
  }
  float acc = 0.f;
  #pragma unroll
  for (int k = 0; k < CHAINS; ++k) acc += f[k] + (float)i[k] + (float)j[k] + (float)d[k] + __low2float(h[k]);
  __syncthreads();
  long long t1 = clock64();
  if (acc == 1234.5f) sinkf[0] = acc;   // never true in practice; keeps the work alive
  if (threadIdx.x == 0) { rec[blockIdx.x].sm = smid(); rec[blockIdx.x].t0 = t0; rec[blockIdx.x].t1 = t1; }
}

template <int OP>
static double run_tput(int iters, int reps, const char *name, double opsPerIterPerThread) {
  int dev = 0, nsm = 0; CK(cudaDeviceGetAttribute(&nsm, cudaDevAttrMultiProcessorCount, dev));
  const int threads = 256;
  int perSM = 0; CK(cudaOccupancyMaxActiveBlocksPerMultiprocessor(&perSM, tput_kernel<OP>, threads, 0));
  int blocks = perSM * nsm;
  float *sink; Rec *rec; CK(cudaMalloc(&sink, 4)); CK(cudaMalloc(&rec, blocks * sizeof(Rec)));
  std::vector<Rec> h(blocks);
  double best = 0, bestSec = 0;
  cudaEvent_t e0, e1; CK(cudaEventCreate(&e0)); CK(cudaEventCreate(&e1));
  for (int r = 0; r < reps; ++r) {
    CK(cudaEventRecord(e0));
    tput_kernel<OP><<<blocks, threads>>>(iters, sink, rec);
    CK(cudaGetLastError()); CK(cudaEventRecord(e1)); CK(cudaEventSynchronize(e1));
    float ms = 0; CK(cudaEventElapsedTime(&ms, e0, e1));
    CK(cudaMemcpy(h.data(), rec, blocks * sizeof(Rec), cudaMemcpyDeviceToHost));
    // per SM: work of its blocks / (latest end - earliest start), in SM clocks
    std::map<unsigned, std::pair<long long, long long>> span; std::map<unsigned, int> cnt;
    for (auto &x : h) { auto it = span.find(x.sm);
      if (it == span.end()) span[x.sm] = {x.t0, x.t1};
      else { it->second.first = std::min(it->second.first, x.t0); it->second.second = std::max(it->second.second, x.t1); }
      cnt[x.sm]++; }
    std::vector<double> rate;
    for (auto &kv : span) { double cyc = (double)(kv.second.second - kv.second.first);
      double ops = (double)cnt[kv.first] * threads * iters * 4.0 * opsPerIterPerThread;
      rate.push_back(ops / cyc); }
    std::sort(rate.begin(), rate.end());
    double med = rate[rate.size() / 2];
    if (med > best) { best = med; bestSec = ms * 1e-3; }
  }
  printf("%-22s blocks/SM %d  threads/SM %4d  SMs seen %d  best median lane-ops/clk/SM %7.2f  (kernel %.3f ms)\n",
         name, perSM, perSM * threads, nsm, best, bestSec * 1e3);
  CK(cudaFree(sink)); CK(cudaFree(rec)); CK(cudaEventDestroy(e0)); CK(cudaEventDestroy(e1));
  return best;
}

static void tput(int iters) {
  const char *rv = getenv("BW01_REPS"); const int reps = rv ? atoi(rv) : 15;  // 1 under ncu
  run_tput<0>(iters, reps, "FFMA (fp32 fma)", CHAINS);
  run_tput<1>(iters, reps, "IMAD (int32 mad)", CHAINS);
  run_tput<2>(iters, reps, "IADD (int32 add)", CHAINS);
  run_tput<3>(iters, reps, "FFMA+IMAD (sum)", 2 * CHAINS);
  run_tput<4>(iters, reps, "HFMA2 (fp16x2 fma)", CHAINS);
  run_tput<5>(iters / 16 > 0 ? iters / 16 : 1, reps, "DFMA (fp64 fma)", CHAINS);
  run_tput<6>(iters, reps, "MUFU.EX2 (ex2.approx)", CHAINS);
  run_tput<7>(iters, reps, "IMAD+IADD3 (sum)", 2 * CHAINS);
  run_tput<8>(iters, reps, "FFMA+IADD3 (sum)", 2 * CHAINS);
}

// ---------------------------------------------------------------- chase
__global__ void chase_kernel(const unsigned *next, int steps, unsigned start, long long *cyc, unsigned *sink) {
  unsigned j = start;
  for (int s = 0; s < 1024; ++s) j = next[j];          // warm the TLB and caches (short runs: the GPU is time-sliced)
  long long t0 = clock64();
  for (int s = 0; s < steps; ++s) j = next[j];
  long long t1 = clock64();
  cyc[0] = t1 - t0; sink[0] = j;
}

__global__ void touch_kernel(const unsigned *a, size_t words, unsigned *sink) {
  unsigned acc = 0;
  for (size_t k = blockIdx.x * (size_t)blockDim.x + threadIdx.x; k < words; k += (size_t)gridDim.x * blockDim.x)
    acc += a[k];
  if (acc == 0xdeadbeef) sink[0] = acc;
}

static void chase(int steps) {
  const size_t strideB = 128;                          // one L1/L2 line per hop
  size_t foot[] = {8u<<10, 16u<<10, 32u<<10, 64u<<10, 96u<<10, 128u<<10, 192u<<10, 256u<<10,
                   512u<<10, 1u<<20, 2u<<20, 4u<<20, 8u<<20, 12u<<20, 16u<<20, 20u<<20, 24u<<20,
                   28u<<20, 32u<<20, 48u<<20, 64u<<20, 128u<<20, 256u<<20, 512u<<20};
  size_t maxB = 512u << 20;
  unsigned *d; CK(cudaMalloc(&d, maxB));
  long long *dc; unsigned *ds; CK(cudaMalloc(&dc, sizeof(long long))); CK(cudaMalloc(&ds, 4));
  printf("footprint_KiB  clocks_per_load (minimum over 40 launches of %d dependent loads)\n", steps);
  for (size_t F : foot) {
    size_t n = F / strideB, words = F / 4, step = strideB / 4;
    std::vector<unsigned> idx(n); for (size_t k = 0; k < n; ++k) idx[k] = (unsigned)k;
    srand(12345); for (size_t k = n - 1; k > 0; --k) { size_t r = (size_t)rand() % (k + 1); std::swap(idx[k], idx[r]); }
    std::vector<unsigned> h(words, 0);
    for (size_t k = 0; k < n; ++k) h[idx[k] * step] = idx[(k + 1) % n] * step;   // one random cycle
    CK(cudaMemcpy(d, h.data(), words * 4, cudaMemcpyHostToDevice));
    double best = 1e30;
    touch_kernel<<<96, 256>>>(d, words, ds);           // one pass over the footprint
    CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
    for (int r = 0; r < 40; ++r) {
      // start every launch at a different point of the cycle, so that a launch
      // does not find the lines that the previous launch brought into the caches
      size_t st = ((size_t)r * 1000003u) % n;
      chase_kernel<<<1, 1>>>(d, steps, idx[st] * step, dc, ds);
      CK(cudaGetLastError()); CK(cudaDeviceSynchronize());
      long long c; CK(cudaMemcpy(&c, dc, sizeof c, cudaMemcpyDeviceToHost));
      best = std::min(best, (double)c / steps);
    }
    printf("%13zu  %8.1f\n", F >> 10, best);
  }
  CK(cudaFree(d)); CK(cudaFree(dc)); CK(cudaFree(ds));
}

int main(int argc, char **argv) {
  const char *mode = argc > 1 ? argv[1] : "attrs";
  if (!strcmp(mode, "attrs")) attrs();
  else if (!strcmp(mode, "clusters")) clusters();
  else if (!strcmp(mode, "tput")) tput(argc > 2 ? atoi(argv[2]) : 4096);
  else if (!strcmp(mode, "chase")) chase(argc > 2 ? atoi(argv[2]) : 2000);
  else { fprintf(stderr, "unknown mode %s\n", mode); return 2; }
  return 0;
}
