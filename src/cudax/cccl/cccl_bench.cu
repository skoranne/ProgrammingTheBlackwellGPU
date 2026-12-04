// cccl_bench.cu : Thrust and CUB on the GB10 (CUDA-X chapter, section on CCCL).
//   cccl_bench big   [lgmin lgmax rounds]  reduce / inclusive scan / radix sort, CUB vs Thrust vs own kernels
//   cccl_bench small [rounds]              many small calls: sync, nosync, temp-storage strategies, graphs
//   cccl_bench seg   [rounds]              segmented reduction on uniform and skewed segment lengths
//   cccl_bench fused [rounds]              row softmax: one kernel with BlockLoad/BlockReduce vs device-wide calls
//   cccl_bench alloc [rounds]              cost of cudaMalloc+cudaFree and cudaMallocAsync+cudaFreeAsync by size
// Every result is checked against a host reference; each line starts with RESULT.
#include "cccl_common.h"

#include <cub/cub.cuh>
#include <cuda/functional>
#include <thrust/device_ptr.h>
#include <thrust/execution_policy.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/iterator/transform_iterator.h>
#include <thrust/mr/allocator.h>
#include <thrust/mr/disjoint_pool.h>
#include <thrust/mr/new.h>
#include <thrust/reduce.h>
#include <thrust/scan.h>
#include <thrust/sort.h>
#include <thrust/system/cuda/memory_resource.h>
#include <thrust/transform.h>

static cudaStream_t S;
static int ROUNDS = 7;

static void result(const char *op, const char *impl, int lg, size_t n, const std::vector<double> &t,
                   double rate_num, const char *unit, int ok, const char *extra = "") {
  double mn, md;
  minmed(t, mn, md);
  printf("RESULT op=%s impl=%s lg=%d n=%zu min_ms=%.4f med_ms=%.4f rate=%.3f unit=%s ok=%d %s\n", op, impl,
         lg, n, mn * 1e3, md * 1e3, rate_num / mn, unit, ok, extra);
  fflush(stdout);
}

// time one call: synchronize before and after, wall clock
template <class F> static double timed(F &&f) {
  CK(cudaStreamSynchronize(S));
  double t0 = now_s();
  f();
  CK(cudaStreamSynchronize(S));
  return now_s() - t0;
}

// ---------------------------------------------------------------- own kernels
// A textbook reduction: grid-stride loop, warp shuffles, one atomic per block.
__global__ void own_reduce_k(const float *x, size_t n, float *out) {
  float s = 0.f;
  for (size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; i < n; i += (size_t)gridDim.x * blockDim.x)
    s += x[i];
  for (int o = 16; o > 0; o >>= 1) s += __shfl_down_sync(0xffffffffu, s, o);
  __shared__ float w[32];
  if ((threadIdx.x & 31) == 0) w[threadIdx.x >> 5] = s;
  __syncthreads();
  if (threadIdx.x < 32) {
    s = threadIdx.x < blockDim.x / 32 ? w[threadIdx.x] : 0.f;
    for (int o = 16; o > 0; o >>= 1) s += __shfl_down_sync(0xffffffffu, s, o);
    if (threadIdx.x == 0) atomicAdd(out, s);
  }
}

// The bitonic pass of Chapter "Basic Algorithms" (src/bench/sort.cpp), unchanged.
__global__ void bitonic_k(uint32_t *a, uint32_t half, uint32_t j, uint32_t k) {
  uint32_t t = blockIdx.x * blockDim.x + threadIdx.x;
  if (t >= half) return;
  uint32_t i = ((t & ~(j - 1)) << 1) | (t & (j - 1));  // bit j of i is 0
  uint32_t l = i | j;
  uint32_t x = a[i], y = a[l];
  bool up = (i & k) == 0;
  if ((x > y) == up) {
    a[i] = y;
    a[l] = x;
  }
}
static void bitonic_sort(uint32_t *d, uint32_t n) {
  unsigned grid = (n / 2 + 255) / 256;
  for (uint32_t k = 2; k <= n; k <<= 1)
    for (uint32_t j = k >> 1; j > 0; j >>= 1) bitonic_k<<<grid, 256, 0, S>>>(d, n / 2, j, k);
}

// ---------------------------------------------------------------- a pooled allocator for Thrust
using pool_t = thrust::mr::disjoint_unsynchronized_pool_resource<thrust::system::cuda::memory_resource,
                                                                 thrust::mr::new_delete_resource>;
using pool_alloc_t = thrust::mr::allocator<char, pool_t>;

// ---------------------------------------------------------------- big: reduce, scan, sort
template <class K> static bool check_sorted(const std::vector<K> &out, const Fingerprint<K> &f) {
  for (size_t i = 1; i < out.size(); i++)
    if (out[i - 1] > out[i]) return false;
  return fingerprint(out.data(), out.size()) == f;
}

static void big_reduce(int lg) {
  size_t n = (size_t)1 << lg;
  std::vector<float> h(n);
  double ref = 0;
  for (size_t i = 0; i < n; i++) {
    h[i] = (float)((mix64(i) >> 40) * (1.0 / 16777216.0));
    ref += h[i];
  }
  float *d, *out;
  CK(cudaMalloc(&d, n * 4));
  CK(cudaMalloc(&out, 4));
  CK(cudaMemcpy(d, h.data(), n * 4, cudaMemcpyHostToDevice));
  size_t tb = 0;
  cub::DeviceReduce::Sum(nullptr, tb, d, out, n, S);
  void *tmp;
  CK(cudaMalloc(&tmp, tb));
  int sms;
  CK(cudaDeviceGetAttribute(&sms, cudaDevAttrMultiProcessorCount, 0));
  std::vector<double> tc, tt, to;
  float rc = 0, rt = 0, ro = 0;
  for (int r = 0; r < ROUNDS + 1; r++) {
    double a = timed([&] { cub::DeviceReduce::Sum(tmp, tb, d, out, n, S); });
    CK(cudaMemcpy(&rc, out, 4, cudaMemcpyDeviceToHost));
    double b = timed([&] { rt = thrust::reduce(thrust::cuda::par.on(S), d, d + n, 0.0f); });
    double c = timed([&] {
      CK(cudaMemsetAsync(out, 0, 4, S));
      own_reduce_k<<<sms * 8, 256, 0, S>>>(d, n, out);
    });
    CK(cudaMemcpy(&ro, out, 4, cudaMemcpyDeviceToHost));
    if (r) tc.push_back(a), tt.push_back(b), to.push_back(c);  // round 0 is warm-up
  }
  auto ok = [&](float v) { return std::fabs(v - ref) / ref < 1e-5; };
  char ex[96];
  snprintf(ex, sizeof ex, "relerr=%.2e", std::fabs(rc - ref) / ref);
  result("reduce_f32", "cub", lg, n, tc, n * 4e-9, "GB/s", ok(rc), ex);
  snprintf(ex, sizeof ex, "relerr=%.2e", std::fabs(rt - ref) / ref);
  result("reduce_f32", "thrust", lg, n, tt, n * 4e-9, "GB/s", ok(rt), ex);
  snprintf(ex, sizeof ex, "relerr=%.2e", std::fabs(ro - ref) / ref);
  result("reduce_f32", "own", lg, n, to, n * 4e-9, "GB/s", ok(ro), ex);
  CK(cudaFree(d));
  CK(cudaFree(out));
  CK(cudaFree(tmp));
}

static void big_scan(int lg) {
  size_t n = (size_t)1 << lg;
  std::vector<uint32_t> h(n), ref(n), g(n);
  uint32_t acc = 0;
  for (size_t i = 0; i < n; i++) {
    h[i] = (uint32_t)(mix64(i) & 0xff);
    acc += h[i];
    ref[i] = acc;
  }
  uint32_t *d, *o;
  CK(cudaMalloc(&d, n * 4));
  CK(cudaMalloc(&o, n * 4));
  CK(cudaMemcpy(d, h.data(), n * 4, cudaMemcpyHostToDevice));
  size_t tb = 0;
  cub::DeviceScan::InclusiveSum(nullptr, tb, d, o, n, S);
  void *tmp;
  CK(cudaMalloc(&tmp, tb));
  std::vector<double> tc, tt;
  int okc = 1, okt = 1;
  for (int r = 0; r < ROUNDS + 1; r++) {
    CK(cudaMemsetAsync(o, 0, n * 4, S));
    double a = timed([&] { cub::DeviceScan::InclusiveSum(tmp, tb, d, o, n, S); });
    if (r == 1) {
      CK(cudaMemcpy(g.data(), o, n * 4, cudaMemcpyDeviceToHost));
      okc = g == ref;
    }
    CK(cudaMemsetAsync(o, 0, n * 4, S));
    double b = timed([&] { thrust::inclusive_scan(thrust::cuda::par.on(S), d, d + n, o); });
    if (r == 1) {
      CK(cudaMemcpy(g.data(), o, n * 4, cudaMemcpyDeviceToHost));
      okt = g == ref;
    }
    if (r) tc.push_back(a), tt.push_back(b);
  }
  result("scan_u32", "cub", lg, n, tc, n * 8e-9, "GB/s", okc);
  result("scan_u32", "thrust", lg, n, tt, n * 8e-9, "GB/s", okt);
  CK(cudaFree(d));
  CK(cudaFree(o));
  CK(cudaFree(tmp));
}

template <class K> static void big_sort_keys(int lg, const char *op, bool with_bitonic) {
  size_t n = (size_t)1 << lg;
  std::vector<K> h(n), g(n);
  for (size_t i = 0; i < n; i++) h[i] = (K)mix64(i ^ 0x5555);
  Fingerprint<K> f = fingerprint(h.data(), n);
  K *d, *o, *w;  // d: input, o: CUB output, w: in-place work array for Thrust and bitonic
  CK(cudaMalloc(&d, n * sizeof(K)));
  CK(cudaMalloc(&o, n * sizeof(K)));
  CK(cudaMalloc(&w, n * sizeof(K)));
  CK(cudaMemcpy(d, h.data(), n * sizeof(K), cudaMemcpyHostToDevice));
  size_t tb = 0;
  cub::DeviceRadixSort::SortKeys(nullptr, tb, d, o, n, 0, (int)sizeof(K) * 8, S);
  void *tmp;
  CK(cudaMalloc(&tmp, tb));
  pool_t pool;
  pool_alloc_t alloc(&pool);
  std::vector<double> tc, tt, tp, tb2;
  int okc = 1, okt = 1, okp = 1, okb = 1;
  auto reload = [&] { CK(cudaMemcpyAsync(w, d, n * sizeof(K), cudaMemcpyDeviceToDevice, S)); };
  auto fetch = [&](K *p) {
    CK(cudaMemcpy(g.data(), p, n * sizeof(K), cudaMemcpyDeviceToHost));
    return check_sorted(g, f);
  };
  for (int r = 0; r < ROUNDS + 1; r++) {
    double a = timed([&] { cub::DeviceRadixSort::SortKeys(tmp, tb, d, o, n, 0, (int)sizeof(K) * 8, S); });
    if (r == 1) okc = fetch(o);
    reload();
    double b = timed([&] { thrust::sort(thrust::cuda::par.on(S), w, w + n); });
    if (r == 1) okt = fetch(w);
    reload();
    double c = timed([&] { thrust::sort(thrust::cuda::par(alloc).on(S), w, w + n); });
    if (r == 1) okp = fetch(w);
    double e = 0;
    if (with_bitonic) {
      reload();
      e = timed([&] { bitonic_sort((uint32_t *)w, (uint32_t)n); });
      if (r == 1) okb = fetch(w);
    }
    if (r) tc.push_back(a), tt.push_back(b), tp.push_back(c), tb2.push_back(e);
  }
  result(op, "cub", lg, n, tc, n * 1e-6, "Mkeys/s", okc);
  result(op, "thrust", lg, n, tt, n * 1e-6, "Mkeys/s", okt);
  result(op, "thrust_pool", lg, n, tp, n * 1e-6, "Mkeys/s", okp);
  if (with_bitonic) result(op, "bitonic", lg, n, tb2, n * 1e-6, "Mkeys/s", okb);
  CK(cudaFree(d));
  CK(cudaFree(o));
  CK(cudaFree(w));
  CK(cudaFree(tmp));
}

static void big_sort_pairs(int lg) {
  size_t n = (size_t)1 << lg;
  std::vector<uint32_t> hk(n), hv(n), gk(n), gv(n);
  for (size_t i = 0; i < n; i++) hk[i] = (uint32_t)mix64(i ^ 0x7777), hv[i] = (uint32_t)i;
  uint32_t *dk, *dv, *ok_, *ov, *wk, *wv;
  for (auto p : {&dk, &dv, &ok_, &ov, &wk, &wv}) CK(cudaMalloc(p, n * 4));
  CK(cudaMemcpy(dk, hk.data(), n * 4, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(dv, hv.data(), n * 4, cudaMemcpyHostToDevice));
  size_t tb = 0;
  cub::DeviceRadixSort::SortPairs(nullptr, tb, dk, ok_, dv, ov, n, 0, 32, S);
  void *tmp;
  CK(cudaMalloc(&tmp, tb));
  // a stable sort of (key, original index): keys ascending, equal keys keep index order,
  // and every value points back at its key, so the values are the sorting permutation
  auto check = [&](uint32_t *k, uint32_t *v) {
    CK(cudaMemcpy(gk.data(), k, n * 4, cudaMemcpyDeviceToHost));
    CK(cudaMemcpy(gv.data(), v, n * 4, cudaMemcpyDeviceToHost));
    std::vector<uint8_t> seen(n, 0);
    for (size_t i = 0; i < n; i++) {
      if (gv[i] >= n || seen[gv[i]] || hk[gv[i]] != gk[i]) return 0;
      seen[gv[i]] = 1;
      if (i && (gk[i - 1] > gk[i] || (gk[i - 1] == gk[i] && gv[i - 1] > gv[i]))) return 0;
    }
    return 1;
  };
  std::vector<double> tc, tt;
  int okc = 1, okt = 1;
  for (int r = 0; r < ROUNDS + 1; r++) {
    double a = timed([&] { cub::DeviceRadixSort::SortPairs(tmp, tb, dk, ok_, dv, ov, n, 0, 32, S); });
    if (r == 1) okc = check(ok_, ov);
    CK(cudaMemcpyAsync(wk, dk, n * 4, cudaMemcpyDeviceToDevice, S));
    CK(cudaMemcpyAsync(wv, dv, n * 4, cudaMemcpyDeviceToDevice, S));
    double b = timed([&] { thrust::sort_by_key(thrust::cuda::par.on(S), wk, wk + n, wv); });
    if (r == 1) okt = check(wk, wv);
    if (r) tc.push_back(a), tt.push_back(b);
  }
  result("sort_pairs_u32", "cub", lg, n, tc, n * 1e-6, "Mkeys/s", okc);
  result("sort_pairs_u32", "thrust", lg, n, tt, n * 1e-6, "Mkeys/s", okt);
  for (auto p : {dk, dv, ok_, ov, wk, wv}) CK(cudaFree(p));
  CK(cudaFree(tmp));
}

// ---------------------------------------------------------------- small: launch-overhead regime
static void small_calls(int lg) {
  const int K = 2000;
  size_t n = (size_t)1 << lg;
  std::vector<float> hf(n);
  std::vector<uint32_t> hu(n);
  double refsum = 0;
  uint32_t refscan = 0;
  for (size_t i = 0; i < n; i++) {
    hf[i] = (float)(mix64(i) & 0xff);  // integers: the float sum is exact
    refsum += hf[i];
    hu[i] = (uint32_t)(mix64(i + 99) & 0xff);
    refscan += hu[i];
  }
  float *df, *dout;
  uint32_t *du, *dso;
  CK(cudaMalloc(&df, n * 4));
  CK(cudaMalloc(&du, n * 4));
  CK(cudaMalloc(&dso, n * 4));
  CK(cudaMalloc(&dout, 4));
  CK(cudaMemcpy(df, hf.data(), n * 4, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(du, hu.data(), n * 4, cudaMemcpyHostToDevice));
  size_t tbr = 0, tbs = 0;
  cub::DeviceReduce::Sum(nullptr, tbr, df, dout, n, S);
  cub::DeviceScan::InclusiveSum(nullptr, tbs, du, dso, n, S);
  void *tmp;
  CK(cudaMalloc(&tmp, std::max(tbr, tbs)));
  pool_t pool;
  pool_alloc_t alloc(&pool);

  // a CUDA graph of K prealloc CUB scans
  cudaGraph_t graph;
  cudaGraphExec_t gexec;
  CK(cudaStreamBeginCapture(S, cudaStreamCaptureModeGlobal));
  for (int k = 0; k < K; k++) cub::DeviceScan::InclusiveSum(tmp, tbs, du, dso, n, S);
  CK(cudaStreamEndCapture(S, &graph));
  CK(cudaGraphInstantiate(&gexec, graph, 0));

  const char *names[] = {"red_thrust_sync", "red_cub_prealloc", "red_cub_malloc", "red_cub_mallocasync",
                         "scan_thrust_par", "scan_thrust_nosync", "scan_thrust_nosync_pool",
                         "scan_cub_prealloc", "scan_cub_graph"};
  const int NV = 9;
  std::vector<std::vector<double>> t(NV);
  std::vector<int> ok(NV, 1);
  float hv = 0;
  uint32_t last = 0;
  auto chk_red = [&](int v, float val) { ok[v] &= (val == (float)refsum); };
  auto chk_scan = [&](int v) {
    CK(cudaMemcpy(&last, dso + n - 1, 4, cudaMemcpyDeviceToHost));
    ok[v] &= (last == refscan);
    CK(cudaMemset(dso, 0, n * 4));
  };
  for (int r = 0; r < ROUNDS + 1; r++) {
    double x[NV];
    x[0] = timed([&] {
      for (int k = 0; k < K; k++) hv = thrust::reduce(thrust::cuda::par.on(S), df, df + n, 0.0f);
    });
    chk_red(0, hv);
    x[1] = timed([&] {
      for (int k = 0; k < K; k++) cub::DeviceReduce::Sum(tmp, tbr, df, dout, n, S);
    });
    CK(cudaMemcpy(&hv, dout, 4, cudaMemcpyDeviceToHost));
    chk_red(1, hv);
    x[2] = timed([&] {
      for (int k = 0; k < K; k++) {
        size_t b = 0;
        void *p;
        cub::DeviceReduce::Sum(nullptr, b, df, dout, n, S);
        CK(cudaMalloc(&p, b));
        cub::DeviceReduce::Sum(p, b, df, dout, n, S);
        CK(cudaFree(p));
      }
    });
    CK(cudaMemcpy(&hv, dout, 4, cudaMemcpyDeviceToHost));
    chk_red(2, hv);
    x[3] = timed([&] {
      for (int k = 0; k < K; k++) {
        size_t b = 0;
        void *p;
        cub::DeviceReduce::Sum(nullptr, b, df, dout, n, S);
        CK(cudaMallocAsync(&p, b, S));
        cub::DeviceReduce::Sum(p, b, df, dout, n, S);
        CK(cudaFreeAsync(p, S));
      }
    });
    CK(cudaMemcpy(&hv, dout, 4, cudaMemcpyDeviceToHost));
    chk_red(3, hv);
    x[4] = timed([&] {
      for (int k = 0; k < K; k++) thrust::inclusive_scan(thrust::cuda::par.on(S), du, du + n, dso);
    });
    chk_scan(4);
    x[5] = timed([&] {
      for (int k = 0; k < K; k++) thrust::inclusive_scan(thrust::cuda::par_nosync.on(S), du, du + n, dso);
    });
    chk_scan(5);
    x[6] = timed([&] {
      for (int k = 0; k < K; k++)
        thrust::inclusive_scan(thrust::cuda::par_nosync(alloc).on(S), du, du + n, dso);
    });
    chk_scan(6);
    x[7] = timed([&] {
      for (int k = 0; k < K; k++) cub::DeviceScan::InclusiveSum(tmp, tbs, du, dso, n, S);
    });
    chk_scan(7);
    x[8] = timed([&] { CK(cudaGraphLaunch(gexec, S)); });
    chk_scan(8);
    if (r)
      for (int v = 0; v < NV; v++) t[v].push_back(x[v] / K);
  }
  for (int v = 0; v < NV; v++) {
    double mn, md;
    minmed(t[v], mn, md);
    printf("RESULT op=small impl=%s lg=%d n=%zu calls=%d min_us=%.3f med_us=%.3f ok=%d\n", names[v], lg, n, K,
           mn * 1e6, md * 1e6, ok[v]);
  }
  fflush(stdout);
  CK(cudaGraphExecDestroy(gexec));
  CK(cudaGraphDestroy(graph));
  for (void *p : {(void *)df, (void *)du, (void *)dso, (void *)dout, tmp}) CK(cudaFree(p));
}

// ---------------------------------------------------------------- seg: segmented reduction
template <int BLOCK> __global__ void seg_block_k(const float *x, const int *off, int nseg, float *out) {
  using BR = cub::BlockReduce<float, BLOCK>;
  __shared__ typename BR::TempStorage ts;
  int s = blockIdx.x;
  float v = 0.f;
  for (int i = off[s] + threadIdx.x; i < off[s + 1]; i += BLOCK) v += x[i];
  float tot = BR(ts).Sum(v);
  if (threadIdx.x == 0) out[s] = tot;
}
// one warp per segment, cub::WarpReduce; begin/end arrays so that the hybrid can skip long segments
__global__ void seg_warp_k(const float *x, const int *b, const int *e, int nseg, float *out) {
  using WR = cub::WarpReduce<float>;
  __shared__ typename WR::TempStorage ts[8];
  int w = (blockIdx.x * blockDim.x + threadIdx.x) / 32, lane = threadIdx.x & 31;
  if (w >= nseg) return;  // warp-uniform
  float v = 0.f;
  for (int i = b[w] + lane; i < e[w]; i += 32) v += x[i];
  float t = WR(ts[threadIdx.x / 32]).Sum(v);
  if (lane == 0) out[w] = t;
}
__global__ void seg_thread_k(const float *x, const int *off, int nseg, float *out) {
  int s = blockIdx.x * blockDim.x + threadIdx.x;
  if (s >= nseg) return;
  float v = 0.f;
  for (int i = off[s]; i < off[s + 1]; i++) v += x[i];
  out[s] = v;
}

static std::vector<int> make_offsets(const char *dist, size_t n) {
  std::vector<int> off{0};
  size_t pos = 0, i = 0;
  auto u = [&](uint64_t salt) { return (mix64(i * 7919 + salt) >> 11) * (1.0 / 9007199254740992.0); };
  if (!strcmp(dist, "onebig")) {  // half the elements in one segment, the rest in segments of 1..16
    pos = n / 2;
    off.push_back((int)pos);
  }
  while (pos < n) {
    size_t len;
    if (!strcmp(dist, "uniform")) len = 1024;
    else if (!strcmp(dist, "loguniform")) len = (size_t)std::exp(u(1) * std::log(1048576.0));  // 1 .. 2^20
    else len = 1 + (size_t)(u(2) * 16);
    i++;
    pos = std::min(n, pos + std::max<size_t>(len, 1));
    off.push_back((int)pos);
  }
  return off;
}

static void seg_reduce(const char *dist) {
  const int lg = 26;
  size_t n = (size_t)1 << lg;
  std::vector<int> off = make_offsets(dist, n);
  int ns = (int)off.size() - 1;
  std::vector<float> h(n);
  for (size_t i = 0; i < n; i++) h[i] = (float)((mix64(i + 5) >> 40) * (1.0 / 16777216.0));
  std::vector<double> ref(ns);
  std::vector<int> keys(n);
  int maxlen = 0;
  for (int s = 0; s < ns; s++) {
    double a = 0;
    for (int i = off[s]; i < off[s + 1]; i++) a += h[i], keys[i] = s;
    ref[s] = a;
    maxlen = std::max(maxlen, off[s + 1] - off[s]);
  }
  // hybrid: segments longer than BIG go to DeviceReduce, the rest to DeviceSegmentedReduce
  const int BIG = 1 << 18;
  std::vector<int> hb(off.begin(), off.end() - 1), he(off.begin() + 1, off.end()), bigs;
  for (int s = 0; s < ns; s++)
    if (off[s + 1] - off[s] > BIG) bigs.push_back(s), he[s] = hb[s];  // made empty here
  float *dx, *dout, *dout2;
  int *doff, *dkeys, *dko, *dhb, *dhe;
  CK(cudaMalloc(&dx, n * 4));
  CK(cudaMalloc(&dkeys, n * 4));
  CK(cudaMalloc(&doff, (ns + 1) * 4));
  CK(cudaMalloc(&dhb, ns * 4));
  CK(cudaMalloc(&dhe, ns * 4));
  CK(cudaMalloc(&dout, ns * 4));
  CK(cudaMalloc(&dout2, ns * 4));
  CK(cudaMalloc(&dko, ns * 4));
  CK(cudaMemcpy(dx, h.data(), n * 4, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(dkeys, keys.data(), n * 4, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(doff, off.data(), (ns + 1) * 4, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(dhb, hb.data(), ns * 4, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(dhe, he.data(), ns * 4, cudaMemcpyHostToDevice));
  size_t tb = 0, tb1 = 0;
  cub::DeviceSegmentedReduce::Sum(nullptr, tb, dx, dout, ns, doff, doff + 1, S);
  cub::DeviceReduce::Sum(nullptr, tb1, dx, dout, (int)n, S);
  void *tmp;
  CK(cudaMalloc(&tmp, std::max(tb, tb1)));
  const char *names[] = {"cub_segreduce", "cub_hybrid", "thrust_reduce_by_key", "own_block", "own_thread",
                         "own_warp", "warp_hybrid"};
  const int NV = 7;
  std::vector<std::vector<double>> t(NV);
  std::vector<int> ok(NV, 1);
  std::vector<float> g(ns);
  auto check = [&](int v, float *p) {
    CK(cudaMemcpy(g.data(), p, ns * 4, cudaMemcpyDeviceToHost));
    for (int s = 0; s < ns; s++)
      if (std::fabs(g[s] - ref[s]) > 1e-4 * ref[s] + 1e-3) ok[v] = 0;
    CK(cudaMemset(p, 0, ns * 4));
  };
  for (int r = 0; r < ROUNDS + 1; r++) {
    double x[NV];
    x[0] = timed([&] { cub::DeviceSegmentedReduce::Sum(tmp, tb, dx, dout, ns, doff, doff + 1, S); });
    check(0, dout);
    x[1] = timed([&] {
      cub::DeviceSegmentedReduce::Sum(tmp, tb, dx, dout, ns, dhb, dhe, S);
      for (int s : bigs) cub::DeviceReduce::Sum(tmp, tb1, dx + off[s], dout + s, off[s + 1] - off[s], S);
    });
    check(1, dout);
    x[2] = timed([&] {
      thrust::reduce_by_key(thrust::cuda::par.on(S), dkeys, dkeys + n, dx, dko, dout);
    });
    check(2, dout);
    x[3] = timed([&] { seg_block_k<256><<<ns, 256, 0, S>>>(dx, doff, ns, dout); });
    check(3, dout);
    x[4] = timed([&] { seg_thread_k<<<(ns + 255) / 256, 256, 0, S>>>(dx, doff, ns, dout); });
    check(4, dout);
    unsigned wg = (unsigned)(((size_t)ns * 32 + 255) / 256);
    x[5] = timed([&] { seg_warp_k<<<wg, 256, 0, S>>>(dx, doff, doff + 1, ns, dout); });
    check(5, dout);
    x[6] = timed([&] {  // a warp per short segment, the whole device for each long one
      seg_warp_k<<<wg, 256, 0, S>>>(dx, dhb, dhe, ns, dout);
      for (int s : bigs) cub::DeviceReduce::Sum(tmp, tb1, dx + off[s], dout + s, off[s + 1] - off[s], S);
    });
    check(6, dout);
    if (r)
      for (int v = 0; v < NV; v++) t[v].push_back(x[v]);
  }
  char ex[128];
  snprintf(ex, sizeof ex, "dist=%s segments=%d maxlen=%d bigsegs=%zu", dist, ns, maxlen, bigs.size());
  for (int v = 0; v < NV; v++) result("segreduce", names[v], lg, n, t[v], n * 4e-9, "GB/s", ok[v], ex);
  for (void *p : {(void *)dx, (void *)dkeys, (void *)doff, (void *)dhb, (void *)dhe, (void *)dout,
                  (void *)dout2, (void *)dko, tmp})
    CK(cudaFree(p));
}

// ---------------------------------------------------------------- fused: row softmax
template <int BLOCK, int ITEMS> __global__ void softmax_fused_k(const float *x, float *y, int cols) {
  using BL = cub::BlockLoad<float, BLOCK, ITEMS, cub::BLOCK_LOAD_WARP_TRANSPOSE>;
  using BS = cub::BlockStore<float, BLOCK, ITEMS, cub::BLOCK_STORE_WARP_TRANSPOSE>;
  using BR = cub::BlockReduce<float, BLOCK>;
  __shared__ union {
    typename BL::TempStorage load;
    typename BS::TempStorage store;
    typename BR::TempStorage red;
  } ts;
  __shared__ float bcast;
  const float *row = x + (size_t)blockIdx.x * cols;
  float v[ITEMS];
  BL(ts.load).Load(row, v);
  __syncthreads();
  float m = v[0];
  for (int i = 1; i < ITEMS; i++) m = fmaxf(m, v[i]);
  m = BR(ts.red).Reduce(m, cuda::maximum<float>{});
  if (threadIdx.x == 0) bcast = m;
  __syncthreads();
  m = bcast;
  float s = 0.f;
  for (int i = 0; i < ITEMS; i++) s += (v[i] = __expf(v[i] - m));
  s = BR(ts.red).Sum(s);
  if (threadIdx.x == 0) bcast = s;
  __syncthreads();
  float inv = 1.f / bcast;
  for (int i = 0; i < ITEMS; i++) v[i] *= inv;
  BS(ts.store).Store(y + (size_t)blockIdx.x * cols, v);
}
struct ExpSub {
  const float *x, *mx;
  int cols;
  __device__ float operator()(size_t i) const { return __expf(x[i] - mx[i / cols]); }
};
struct DivRow {
  const float *e, *sum;
  int cols;
  __device__ float operator()(size_t i) const { return e[i] / sum[i / cols]; }
};
struct ExpSubDiv {
  const float *x, *mx, *sum;
  int cols;
  __device__ float operator()(size_t i) const { return __expf(x[i] - mx[i / cols]) / sum[i / cols]; }
};

template <int ITEMS> static void softmax(int cols) {
  const int BLOCK = 256;
  const int lg = 26;
  size_t n = (size_t)1 << lg;
  int rows = (int)(n / cols);
  std::vector<float> h(n), g(n);
  for (size_t i = 0; i < n; i++) h[i] = (float)(((mix64(i + 3) >> 40) * (1.0 / 16777216.0)) * 8.0 - 4.0);
  float *dx, *dy, *mx, *sm;
  int *off;
  CK(cudaMalloc(&dx, n * 4));
  CK(cudaMalloc(&dy, n * 4));
  CK(cudaMalloc(&mx, rows * 4));
  CK(cudaMalloc(&sm, rows * 4));
  CK(cudaMalloc(&off, (rows + 1) * 4));
  std::vector<int> ho(rows + 1);
  for (int r = 0; r <= rows; r++) ho[r] = r * cols;
  CK(cudaMemcpy(off, ho.data(), (rows + 1) * 4, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(dx, h.data(), n * 4, cudaMemcpyHostToDevice));
  auto cnt = thrust::counting_iterator<size_t>(0);
  auto expit = thrust::make_transform_iterator(cnt, ExpSub{dx, mx, cols});
  size_t t1 = 0, t2 = 0;
  cub::DeviceSegmentedReduce::Max(nullptr, t1, dx, mx, rows, off, off + 1, S);
  cub::DeviceSegmentedReduce::Sum(nullptr, t2, expit, sm, rows, off, off + 1, S);
  void *tmp;
  CK(cudaMalloc(&tmp, std::max(t1, t2)));
  // reference in double
  double maxerr[3] = {0, 0, 0};
  std::vector<double> ref(n);
  for (int r = 0; r < rows; r++) {
    double m = -1e30, s = 0;
    for (int c = 0; c < cols; c++) m = std::max(m, (double)h[(size_t)r * cols + c]);
    for (int c = 0; c < cols; c++) s += std::exp(h[(size_t)r * cols + c] - m);
    for (int c = 0; c < cols; c++) ref[(size_t)r * cols + c] = std::exp(h[(size_t)r * cols + c] - m) / s;
  }
  auto check = [&](int v) {
    CK(cudaMemcpy(g.data(), dy, n * 4, cudaMemcpyDeviceToHost));
    for (size_t i = 0; i < n; i++) maxerr[v] = std::max(maxerr[v], std::fabs(g[i] - ref[i]) / ref[i]);
    CK(cudaMemset(dy, 0, n * 4));
  };
  const char *names[] = {"fused_block", "device_4pass", "device_3pass_iter"};
  std::vector<std::vector<double>> t(3);
  for (int r = 0; r < ROUNDS + 1; r++) {
    double x[3];
    x[0] = timed([&] { softmax_fused_k<BLOCK, ITEMS><<<rows, BLOCK, 0, S>>>(dx, dy, cols); });
    if (r == 1) check(0);
    x[1] = timed([&] {  // max, exp into y, sum of y, divide: four device-wide passes
      cub::DeviceSegmentedReduce::Max(tmp, t1, dx, mx, rows, off, off + 1, S);
      thrust::transform(thrust::cuda::par_nosync.on(S), cnt, cnt + n, dy, ExpSub{dx, mx, cols});
      cub::DeviceSegmentedReduce::Sum(tmp, t2, dy, sm, rows, off, off + 1, S);
      thrust::transform(thrust::cuda::par_nosync.on(S), cnt, cnt + n, dy, DivRow{dy, sm, cols});
    });
    if (r == 1) check(1);
    x[2] = timed([&] {  // the exponential fused into the sum by a transform iterator
      cub::DeviceSegmentedReduce::Max(tmp, t1, dx, mx, rows, off, off + 1, S);
      cub::DeviceSegmentedReduce::Sum(tmp, t2, expit, sm, rows, off, off + 1, S);
      thrust::transform(thrust::cuda::par_nosync.on(S), cnt, cnt + n, dy, ExpSubDiv{dx, mx, sm, cols});
    });
    if (r == 1) check(2);
    if (r)
      for (int v = 0; v < 3; v++) t[v].push_back(x[v]);
  }
  for (int v = 0; v < 3; v++) {
    char ex[96];
    snprintf(ex, sizeof ex, "cols=%d rows=%d maxrelerr=%.2e", cols, rows, maxerr[v]);
    result("softmax", names[v], lg, n, t[v], n * 8e-9, "GB/s", maxerr[v] < 1e-5, ex);
  }
  for (void *p : {(void *)dx, (void *)dy, (void *)mx, (void *)sm, (void *)off, tmp}) CK(cudaFree(p));
}

// ---------------------------------------------------------------- alloc: what a temporary allocation costs
static void alloc_cost() {
  for (int lg = 20; lg <= 30; lg += 2) {
    size_t b = (size_t)1 << lg;
    std::vector<double> t1, t2, t3;
    for (int r = 0; r < ROUNDS + 1; r++) {
      void *p;
      double a = timed([&] {
        CK(cudaMalloc(&p, b));
        CK(cudaFree(p));
      });
      double c = timed([&] {  // allocate, touch every page once from the GPU, free
        CK(cudaMalloc(&p, b));
        CK(cudaMemsetAsync(p, 0, b, S));
        CK(cudaFree(p));
      });
      double e = timed([&] {  // stream-ordered pool: memory stays in the pool after the first round
        CK(cudaMallocAsync(&p, b, S));
        CK(cudaFreeAsync(p, S));
      });
      if (r) t1.push_back(a), t2.push_back(c), t3.push_back(e);
    }
    double mn, md;
    minmed(t1, mn, md);
    printf("RESULT op=alloc impl=malloc_free lg=%d bytes=%zu min_ms=%.4f med_ms=%.4f\n", lg, b, mn * 1e3, md * 1e3);
    minmed(t2, mn, md);
    printf("RESULT op=alloc impl=malloc_memset_free lg=%d bytes=%zu min_ms=%.4f med_ms=%.4f\n", lg, b, mn * 1e3, md * 1e3);
    minmed(t3, mn, md);
    printf("RESULT op=alloc impl=mallocasync_freeasync lg=%d bytes=%zu min_ms=%.4f med_ms=%.4f\n", lg, b, mn * 1e3, md * 1e3);
    fflush(stdout);
  }
}

int main(int argc, char **argv) {
  std::string mode = argc > 1 ? argv[1] : "big";
  // a blocking stream: the synchronous cudaMemcpy/cudaMemset of the checks (legacy default stream)
  // are then ordered with the timed work on S
  CK(cudaStreamCreate(&S));
  cudaDeviceProp p;
  CK(cudaGetDeviceProperties(&p, 0));
  printf("# device %s sm_%d%d SMs=%d CCCL %d.%d.%d\n", p.name, p.major, p.minor, p.multiProcessorCount,
         CCCL_MAJOR_VERSION, CCCL_MINOR_VERSION, CCCL_PATCH_VERSION);
  if (mode == "big") {
    int lo = argc > 2 ? atoi(argv[2]) : 20, hi = argc > 3 ? atoi(argv[3]) : 28;
    if (argc > 4) ROUNDS = atoi(argv[4]);
    const char *ops = argc > 5 ? argv[5] : "rsk8p";
    for (int lg = lo; lg <= hi; lg += 2) {
      if (strchr(ops, 'r')) big_reduce(lg);
      if (strchr(ops, 's')) big_scan(lg);
      if (strchr(ops, 'k')) big_sort_keys<uint32_t>(lg, "sort_u32", lg <= 26);
      if (strchr(ops, '8')) big_sort_keys<uint64_t>(lg, "sort_u64", false);
      if (strchr(ops, 'p')) big_sort_pairs(lg);
    }
  } else if (mode == "small") {
    if (argc > 2) ROUNDS = atoi(argv[2]);
    for (int lg : {10, 14, 18}) small_calls(lg);
  } else if (mode == "seg") {
    if (argc > 2) ROUNDS = atoi(argv[2]);
    for (const char *d : {"uniform", "loguniform", "onebig"}) seg_reduce(d);
  } else if (mode == "fused") {
    if (argc > 2) ROUNDS = atoi(argv[2]);
    softmax<4>(1024);
    softmax<16>(4096);
  } else if (mode == "alloc") {
    if (argc > 2) ROUNDS = atoi(argv[2]);
    alloc_cost();
  }
  return 0;
}
