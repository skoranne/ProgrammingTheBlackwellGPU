// libcuxx.cu : libcu++ (CCCL 3.0.1 in CUDA 13.0) on the GB10.
//   libcuxx hist  [rounds]  256-bin byte histogram: cuda::atomic_ref with device / system scope in global
//                           memory, block scope in shared memory, and cub::DeviceHistogram
//   libcuxx ping  [iters]   CPU <-> GPU round trips through one cuda::atomic_ref<int, thread_scope_system>
//                           in malloc'd, managed and pinned host memory
//   libcuxx tile  [rounds]  row sums of a matrix (cuda::std::mdspan) staged through shared memory with
//                           cuda::memcpy_async and two cuda::barrier, against plain loads
#include "cccl_common.h"

#include <atomic>
#include <cooperative_groups.h>
#include <cub/cub.cuh>
#include <cuda/atomic>
#include <cuda/barrier>
#include <cuda/std/mdspan>
#include <cuda/std/span>
#include <cuda/stream_ref>
#include <thread>

namespace cg = cooperative_groups;
static cudaStream_t S;
static int ROUNDS = 7;

template <class F> static double timed(F &&f) {
  CK(cudaStreamSynchronize(S));
  double t0 = now_s();
  f();
  CK(cudaStreamSynchronize(S));
  return now_s() - t0;
}

// ---------------------------------------------------------------- histogram
template <cuda::thread_scope Scope>
__global__ void hist_global_k(cuda::std::span<const uint32_t> words, unsigned *hist) {
  for (size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; i < words.size(); i += (size_t)gridDim.x * blockDim.x) {
    uint32_t w = words[i];
    for (int b = 0; b < 4; b++, w >>= 8)
      cuda::atomic_ref<unsigned, Scope>(hist[w & 0xff]).fetch_add(1u, cuda::std::memory_order_relaxed);
  }
}
__global__ void hist_shared_k(cuda::std::span<const uint32_t> words, unsigned *hist) {
  __shared__ unsigned sh[256];
  for (int b = threadIdx.x; b < 256; b += blockDim.x) sh[b] = 0;
  __syncthreads();
  for (size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; i < words.size(); i += (size_t)gridDim.x * blockDim.x) {
    uint32_t w = words[i];
    for (int b = 0; b < 4; b++, w >>= 8)
      cuda::atomic_ref<unsigned, cuda::thread_scope_block>(sh[w & 0xff]).fetch_add(1u, cuda::std::memory_order_relaxed);
  }
  __syncthreads();
  for (int b = threadIdx.x; b < 256; b += blockDim.x)
    if (sh[b]) cuda::atomic_ref<unsigned, cuda::thread_scope_device>(hist[b]).fetch_add(sh[b], cuda::std::memory_order_relaxed);
}

static void hist(const char *dist) {
  const size_t n = (size_t)1 << 28;  // bytes
  std::vector<uint8_t> h(n);
  for (size_t i = 0; i < n; i++)
    h[i] = !strcmp(dist, "uniform") ? (uint8_t)(mix64(i) >> 56) : ((mix64(i) & 15) ? 7 : (uint8_t)(mix64(i) >> 56));
  std::vector<unsigned> ref(256, 0), g(256);
  for (size_t i = 0; i < n; i++) ref[h[i]]++;
  uint8_t *d;
  unsigned *dh;
  CK(cudaMalloc(&d, n));
  CK(cudaMalloc(&dh, 256 * 4));
  CK(cudaMemcpy(d, h.data(), n, cudaMemcpyHostToDevice));
  int sms;
  CK(cudaDeviceGetAttribute(&sms, cudaDevAttrMultiProcessorCount, 0));
  cuda::std::span<const uint32_t> words((const uint32_t *)d, n / 4);
  size_t tb = 0;
  cub::DeviceHistogram::HistogramEven(nullptr, tb, d, dh, 257, 0, 256, (int)n, S);
  void *tmp;
  CK(cudaMalloc(&tmp, tb));
  const char *names[] = {"global_device_scope", "global_system_scope", "shared_block_scope", "cub_histogram_even"};
  std::vector<std::vector<double>> t(4);
  int ok[4] = {1, 1, 1, 1};
  for (int r = 0; r < ROUNDS + 1; r++) {
    double x[4];
    for (int v = 0; v < 4; v++) {
      x[v] = timed([&] {
        CK(cudaMemsetAsync(dh, 0, 256 * 4, S));
        if (v == 0) hist_global_k<cuda::thread_scope_device><<<sms * 8, 256, 0, S>>>(words, dh);
        if (v == 1) hist_global_k<cuda::thread_scope_system><<<sms * 8, 256, 0, S>>>(words, dh);
        if (v == 2) hist_shared_k<<<sms * 8, 256, 0, S>>>(words, dh);
        if (v == 3) cub::DeviceHistogram::HistogramEven(tmp, tb, d, dh, 257, 0, 256, (int)n, S);
      });
      CK(cudaMemcpy(g.data(), dh, 256 * 4, cudaMemcpyDeviceToHost));
      ok[v] &= g == ref;
    }
    if (r)
      for (int v = 0; v < 4; v++) t[v].push_back(x[v]);
  }
  for (int v = 0; v < 4; v++) {
    double mn, md;
    minmed(t[v], mn, md);
    printf("RESULT op=hist dist=%s impl=%s n=%zu min_ms=%.4f med_ms=%.4f rate=%.3f unit=GB/s ok=%d\n", dist,
           names[v], n, mn * 1e3, md * 1e3, n * 1e-9 / mn, ok[v]);
  }
  fflush(stdout);
  CK(cudaFree(d));
  CK(cudaFree(dh));
  CK(cudaFree(tmp));
}

// ---------------------------------------------------------------- CPU <-> GPU ping-pong
__global__ void pong_k(int *flag, int iters, int *status) {
  cuda::atomic_ref<int, cuda::thread_scope_system> f(*flag);
  for (int i = 0; i < iters; i++) {
    long long t0 = clock64();
    while (f.load(cuda::std::memory_order_acquire) != 2 * i + 1)
      if (clock64() - t0 > 6000000000ll) {  // about 2 s: give up rather than hang the GPU
        *status = -1 - i;
        return;
      }
    f.store(2 * i + 2, cuda::std::memory_order_release);
  }
  *status = iters;
}
static void ping(const char *kind, int *flag, int iters) {
  int *status;
  CK(cudaMallocManaged(&status, 4));
  std::vector<double> t;
  bool ok = true;
  for (int r = 0; r < 5 && ok; r++) {
    *flag = 0;
    *status = 0;
    cuda::atomic_ref<int, cuda::thread_scope_system> f(*flag);
    pong_k<<<1, 1, 0, S>>>(flag, iters, status);
    // wait for the first round trip before starting the clock (kernel launch latency excluded)
    f.store(1, cuda::std::memory_order_release);
    double tw = now_s();
    while (f.load(cuda::std::memory_order_acquire) != 2)
      if (now_s() - tw > 5) { ok = false; break; }
    double t0 = now_s();
    for (int i = 1; i < iters && ok; i++) {
      f.store(2 * i + 1, cuda::std::memory_order_release);
      while (f.load(cuda::std::memory_order_acquire) != 2 * i + 2)
        if (now_s() - t0 > 10) { ok = false; break; }
    }
    double dt = now_s() - t0;
    CK(cudaStreamSynchronize(S));
    ok = ok && *status == iters;
    t.push_back(dt / (iters - 1));
  }
  double mn, md;
  minmed(t, mn, md);
  printf("RESULT op=pingpong mem=%s iters=%d min_us=%.3f med_us=%.3f ok=%d\n", kind, iters, mn * 1e6, md * 1e6, ok);
  fflush(stdout);
  CK(cudaFree(status));
}

// ---------------------------------------------------------------- memcpy_async + barrier tile reduction
using mat_t = cuda::std::mdspan<const float, cuda::std::dextents<int, 2>>;
constexpr int CH = 1024;  // floats per chunk staged in shared memory

__global__ void rowsum_plain_k(mat_t A, float *out) {
  using BR = cub::BlockReduce<float, 256>;
  __shared__ typename BR::TempStorage ts;
  int r = blockIdx.x;
  float s = 0.f;
  for (int c = threadIdx.x; c < A.extent(1); c += blockDim.x) s += A(r, c);
  s = BR(ts).Sum(s);
  if (threadIdx.x == 0) out[r] = s;
}

__global__ void rowsum_async_k(mat_t A, float *out) {
  using BR = cub::BlockReduce<float, 256>;
  __shared__ typename BR::TempStorage ts;
  __shared__ alignas(16) float buf[2][CH];
#pragma nv_diag_suppress static_var_with_dynamic_init
  __shared__ cuda::barrier<cuda::thread_scope_block> bar[2];
  auto block = cg::this_thread_block();
  if (block.thread_rank() == 0) {
    init(&bar[0], block.size());
    init(&bar[1], block.size());
  }
  block.sync();
  int r = blockIdx.x, nch = A.extent(1) / CH;
  const float *row = &A(r, 0);
  cuda::memcpy_async(block, buf[0], row, cuda::aligned_size_t<16>(CH * sizeof(float)), bar[0]);
  float s = 0.f;
  for (int k = 0; k < nch; k++) {
    if (k + 1 < nch)  // prefetch the next chunk into the other buffer
      cuda::memcpy_async(block, buf[(k + 1) & 1], row + (k + 1) * CH, cuda::aligned_size_t<16>(CH * sizeof(float)),
                         bar[(k + 1) & 1]);
    bar[k & 1].arrive_and_wait();  // chunk k has landed
    for (int c = threadIdx.x; c < CH; c += blockDim.x) s += buf[k & 1][c];
    block.sync();  // everyone is done with buf[k&1] before it is refilled
  }
  s = BR(ts).Sum(s);
  if (threadIdx.x == 0) out[r] = s;
}

static void tile(int rows, int cols) {
  size_t n = (size_t)rows * cols;
  std::vector<float> h(n), g(rows);
  for (size_t i = 0; i < n; i++) h[i] = (float)((mix64(i + 11) >> 40) * (1.0 / 16777216.0));
  std::vector<double> ref(rows, 0.0);
  for (int r = 0; r < rows; r++)
    for (int c = 0; c < cols; c++) ref[r] += h[(size_t)r * cols + c];
  float *d, *o;
  CK(cudaMalloc(&d, n * 4));
  CK(cudaMalloc(&o, rows * 4));
  CK(cudaMemcpy(d, h.data(), n * 4, cudaMemcpyHostToDevice));
  mat_t A(d, rows, cols);
  cuda::stream_ref sr{S};  // a non-owning, typed view of the stream
  std::vector<double> t0, t1;
  int ok0 = 1, ok1 = 1;
  auto check = [&](int &ok) {
    CK(cudaMemcpy(g.data(), o, rows * 4, cudaMemcpyDeviceToHost));
    for (int r = 0; r < rows; r++)
      if (std::fabs(g[r] - ref[r]) > 1e-5 * ref[r]) ok = 0;
  };
  for (int r = 0; r < ROUNDS + 1; r++) {
    double a = timed([&] { rowsum_plain_k<<<rows, 256, 0, sr.get()>>>(A, o); });
    check(ok0);
    double b = timed([&] { rowsum_async_k<<<rows, 256, 0, sr.get()>>>(A, o); });
    check(ok1);
    if (r) t0.push_back(a), t1.push_back(b);
  }
  sr.wait();
  double mn, md;
  minmed(t0, mn, md);
  printf("RESULT op=rowsum impl=plain rows=%d cols=%d min_ms=%.4f med_ms=%.4f rate=%.3f unit=GB/s ok=%d\n", rows,
         cols, mn * 1e3, md * 1e3, n * 4e-9 / mn, ok0);
  minmed(t1, mn, md);
  printf("RESULT op=rowsum impl=memcpy_async_2stage rows=%d cols=%d min_ms=%.4f med_ms=%.4f rate=%.3f unit=GB/s ok=%d\n",
         rows, cols, mn * 1e3, md * 1e3, n * 4e-9 / mn, ok1);
  fflush(stdout);
  CK(cudaFree(d));
  CK(cudaFree(o));
}

int main(int argc, char **argv) {
  std::string mode = argc > 1 ? argv[1] : "hist";
  CK(cudaStreamCreate(&S));  // blocking: ordered with the legacy-stream copies of the checks
  if (mode == "hist") {
    if (argc > 2) ROUNDS = atoi(argv[2]);
    hist("uniform");
    hist("skewed");
  } else if (mode == "ping") {
    int iters = argc > 2 ? atoi(argv[2]) : 20000;
    int pma = 0, cma = 0, hcp = 0;
    CK(cudaDeviceGetAttribute(&pma, cudaDevAttrPageableMemoryAccess, 0));
    CK(cudaDeviceGetAttribute(&cma, cudaDevAttrConcurrentManagedAccess, 0));
    CK(cudaDeviceGetAttribute(&hcp, cudaDevAttrPageableMemoryAccessUsesHostPageTables, 0));
    printf("# pageableMemoryAccess=%d concurrentManagedAccess=%d usesHostPageTables=%d\n", pma, cma, hcp);
    if (pma) {
      int *f = (int *)aligned_alloc(64, 64);
      ping("malloc", f, iters);
      free(f);
    }
    if (cma) {
      int *f;
      CK(cudaMallocManaged(&f, 64));
      ping("managed", f, iters);
      CK(cudaFree(f));
    }
    int *f;
    CK(cudaMallocHost(&f, 64));
    ping("pinned", f, iters);
    CK(cudaFreeHost(f));
  } else if (mode == "tile") {
    if (argc > 2) ROUNDS = atoi(argv[2]);
    tile(1 << 14, 1 << 12);
    tile(1 << 10, 1 << 16);
  }
  return 0;
}
