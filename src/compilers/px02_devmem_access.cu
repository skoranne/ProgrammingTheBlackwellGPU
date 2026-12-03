// px02_devmem_access.cu : how the placement and the pattern of memory accesses
// change the time of a kernel (chapter "Memory as the GPU Sees It").
//   stride   : y[i] = x[o + i*stride], stride 1..64, and two random gathers
//   layout   : array of structures against structure of arrays
//   hist     : byte histogram and pair distribution, global against shared bins
//   ring     : the 64-word window of power.cpp in local, shared and global memory
//   table    : a 256-entry table in constant memory and in global memory
// Build: nvcc -O3 -std=c++17 -arch=sm_121 px02_devmem_access.cu -o px02_devmem_access   (GB10)
//        nvcc -O3 -std=c++14 px02_devmem_access.cu -o px02_devmem_access                 (Tegra X2, CUDA 10.2)
// PX02_SMALL=1 divides the array sizes by four (and the atoms of the pair distribution by
// four) for a device with 8 GB.
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <cuda_runtime.h>
#define HD __host__ __device__
#define CK(call) do { cudaError_t e_ = (call); if (e_ != cudaSuccess) { \
  fprintf(stderr, "CUDA error %s at line %d\n", cudaGetErrorString(e_), __LINE__); exit(2); } } while (0)
static double now() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}
static int rep_mult = 1;   // PX02_REPS multiplies every repetition count
template <class F> static double best_of(int reps, F f) {
  double best = 1e300; reps *= rep_mult;
  for (int r = 0; r < reps; r++) { double t = now(); f(); CK(cudaDeviceSynchronize()); t = now() - t; if (t < best) best = t; }
  return best;
}
HD static inline uint64_t mix64(uint64_t x) {
  x += 0x9E3779B97F4A7C15ull;
  x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;
  x = (x ^ (x >> 27)) * 0x94D049BB133111EBull;
  return x ^ (x >> 31);
}

// ---------------------------------------------------------------- stride
__global__ void fill_k(float *x, size_t n) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) x[i] = (float)(i & 4095);
}
__global__ void gather_k(const float *x, float *y, size_t n, size_t stride) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) y[i] = x[i * stride];
}
// the same number of loads, at pseudo-random places among the first m elements
__global__ void scatter_read_k(const float *x, float *y, size_t n, size_t m) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) y[i] = x[mix64(i) & (m - 1)];
}
// the cost of the index computation alone
__global__ void scatter_index_k(float *y, size_t n, size_t m) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) y[i] = (float)(mix64(i) & (m - 1) & 4095);
}

// ---------------------------------------------------------------- layout
struct Particle { float x, y, z, vx, vy, vz, m, q; };   // 32 bytes
__global__ void aos_one_k(Particle *p, size_t n, float dt) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) p[i].x += dt * p[i].vx;
}
__global__ void soa_one_k(float *x, const float *vx, size_t n, float dt) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) x[i] += dt * vx[i];
}
__global__ void aos_all_k(Particle *p, size_t n, float dt) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) { p[i].x += dt * p[i].vx; p[i].y += dt * p[i].vy; p[i].z += dt * p[i].vz; }
}
__global__ void soa_all_k(float *x, float *y, float *z, const float *vx, const float *vy,
                          const float *vz, size_t n, float dt) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) { x[i] += dt * vx[i]; y[i] += dt * vy[i]; z[i] += dt * vz[i]; }
}

// ---------------------------------------------------------------- histograms
#define PER 64   // items per thread
__global__ void bytes_fill_k(uint8_t *d, size_t n, int constant) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) d[i] = constant ? 7 : (uint8_t)(mix64(i) >> 24);
}
__global__ void hist_global_k(const uint8_t *d, size_t threads, unsigned *hist) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < threads)
    for (int k = 0; k < PER; k++) atomicAdd(&hist[d[i + k * threads]], 1u);
}
__global__ void hist_shared_k(const uint8_t *d, size_t threads, unsigned *hist) {
  __shared__ unsigned sh[256];
  for (int b = threadIdx.x; b < 256; b += blockDim.x) sh[b] = 0;
  __syncthreads();
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < threads)
    for (int k = 0; k < PER; k++) atomicAdd(&sh[d[i + k * threads]], 1u);
  __syncthreads();
  for (int b = threadIdx.x; b < 256; b += blockDim.x)
    if (sh[b]) atomicAdd(&hist[b], sh[b]);
}
// the pair distribution kernel of src/bench/pdf.cpp and its variant without shared memory
static const int NB = 1024;
HD static inline float unit_float(uint64_t x) { return (float)(mix64(x) >> 40) * (1.0f / 16777216.0f); }
HD static inline int pair_bin(const float *p, int i, int j, float scale) {
  float dx = p[3 * i] - p[3 * j], dy = p[3 * i + 1] - p[3 * j + 1], dz = p[3 * i + 2] - p[3 * j + 2];
  return (int)(sqrtf(dx * dx + dy * dy + dz * dz) * scale);
}
__global__ void pdf_shared_k(const float *p, int n, float scale, unsigned *hist) {
  __shared__ unsigned sh[NB];
  for (int b = threadIdx.x; b < NB; b += blockDim.x) sh[b] = 0;
  __syncthreads();
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n)
    for (int j = i + 1; j < n; j++) atomicAdd(&sh[pair_bin(p, i, j, scale)], 1u);
  __syncthreads();
  for (int b = threadIdx.x; b < NB; b += blockDim.x)
    if (sh[b]) atomicAdd(&hist[b], sh[b]);
}
__global__ void pdf_global_k(const float *p, int n, float scale, unsigned *hist) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n)
    for (int j = i + 1; j < n; j++) atomicAdd(&hist[pair_bin(p, i, j, scale)], 1u);
}

// ---------------------------------------------------------------- ring
// sim_word of src/bench/power.cpp with the 64-word window behind an accessor
#define RING_BODY(R)                                                          \
  for (int k = 0; k < 64; k++) R(k) = mix64(word * 64 + k);                   \
  uint64_t sw = 0, on = 0;                                                    \
  for (int g = 0; g < gates; g++) {                                           \
    uint64_t r = mix64(0xC0FFEEull + g);                                      \
    int o1 = 1 + (int)(r & 63), o2 = 1 + (int)((r >> 8) & 63);                \
    int cap = 1 + (int)((r >> 16) & 7);                                       \
    int p = g & 63;                                                           \
    uint64_t v = ~(R((p - o1) & 63) & R((p - o2) & 63));                      \
    R(p) = v;                                                                 \
    sw += (uint64_t)cap * __popcll((v ^ (v >> 1)) & 0x7FFFFFFFFFFFFFFFull);   \
    on += __popcll(v);                                                        \
  }
#define RBS 64   // block size of the ring kernels
__global__ void ring_local_k(uint64_t *swo, uint64_t *ono, uint32_t words, int gates) {
  uint32_t word = blockIdx.x * blockDim.x + threadIdx.x;
  if (word >= words) return;
  uint64_t ring[64];
#define R_LOCAL(k) ring[k]
  RING_BODY(R_LOCAL)
  swo[word] = sw; ono[word] = on;
}
__global__ void ring_shared_k(uint64_t *swo, uint64_t *ono, uint32_t words, int gates) {
  __shared__ uint64_t sh[64 * RBS];            // 32 KB: word k of thread t at sh[k*RBS + t]
  uint32_t word = blockIdx.x * blockDim.x + threadIdx.x;
  if (word >= words) return;
  int t = threadIdx.x;
#define R_SHARED(k) sh[(k) * RBS + t]
  RING_BODY(R_SHARED)
  swo[word] = sw; ono[word] = on;
}
// scratch in global memory, word k of thread w at scr[k*words + w]: a warp touches 32 neighbors
__global__ void ring_global_soa_k(uint64_t *swo, uint64_t *ono, uint32_t words, int gates, uint64_t *scr) {
  uint32_t word = blockIdx.x * blockDim.x + threadIdx.x;
  if (word >= words) return;
#define R_GSOA(k) scr[(size_t)(k) * words + word]
  RING_BODY(R_GSOA)
  swo[word] = sw; ono[word] = on;
}
// scratch in global memory, the 64 words of thread w together at scr[w*64 + k]
__global__ void ring_global_aos_k(uint64_t *swo, uint64_t *ono, uint32_t words, int gates, uint64_t *scr) {
  uint32_t word = blockIdx.x * blockDim.x + threadIdx.x;
  if (word >= words) return;
#define R_GAOS(k) scr[(size_t)word * 64 + (k)]
  RING_BODY(R_GAOS)
  swo[word] = sw; ono[word] = on;
}

// ---------------------------------------------------------------- table
__constant__ float ctab[256];
__global__ void table_const_k(float *y, size_t n) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  uint32_t s = (uint32_t)i; float acc = 0;
  for (int k = 0; k < 64; k++) { s = s * 1664525u + 1013904223u; acc += ctab[s >> 24]; }
  y[i] = acc;
}
__global__ void table_global_k(float *y, size_t n, const float *tab) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  uint32_t s = (uint32_t)i; float acc = 0;
  for (int k = 0; k < 64; k++) { s = s * 1664525u + 1013904223u; acc += tab[s >> 24]; }
  y[i] = acc;
}
__global__ void table_shared_k(float *y, size_t n, const float *tab) {
  __shared__ float st[256];
  for (int b = threadIdx.x; b < 256; b += blockDim.x) st[b] = tab[b];
  __syncthreads();
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  uint32_t s = (uint32_t)i; float acc = 0;
  for (int k = 0; k < 64; k++) { s = s * 1664525u + 1013904223u; acc += st[s >> 24]; }
  y[i] = acc;
}

template <class T> static T *dev_alloc(size_t n) { T *p; CK(cudaMalloc(&p, n * sizeof(T))); return p; }
template <class T> static double checksum(const T *d, size_t n, size_t step) {
  std::vector<T> h(n); CK(cudaMemcpy(h.data(), d, n * sizeof(T), cudaMemcpyDeviceToHost));
  double s = 0; for (size_t i = 0; i < n; i += step) s += (double)h[i]; return s;
}

int main(int argc, char **argv) {
  const char *what = argc > 1 ? argv[1] : "all";
  if (getenv("PX02_REPS")) rep_mult = atoi(getenv("PX02_REPS"));
  const int small = getenv("PX02_SMALL") ? 2 : 0;       // log2 of the size reduction
  auto on = [&](const char *w) { return !strcmp(what, "all") || !strcmp(what, w); };
  const int BS = 256;
  if (on("stride")) {
    size_t n = 1ul << (24 - small), big = n * 64;        // 2^24 loads from up to 4 GB
    float *x = dev_alloc<float>(big + 64), *y = dev_alloc<float>(n);
    unsigned grid = (unsigned)(n / BS);
    fill_k<<<(unsigned)((big + 64 + BS - 1) / BS), BS>>>(x, big + 64); CK(cudaDeviceSynchronize());
    for (size_t s = 1; s <= 64; s *= 2) {
      double t = best_of(5, [&] { gather_k<<<grid, BS>>>(x, y, n, s); });
      printf("RESULT exp=stride stride=%zu bytes_spanned_per_warp=%zu seconds=%.6f check=%.6e\n", s, 32 * 4 * s, t, checksum(y, n, 4097));
    }
    for (size_t o : {1ul, 8ul, 16ul}) {                  // warp does not start on a 128-byte boundary
      double t = best_of(5, [&] { gather_k<<<grid, BS>>>(x + o, y, n, 1); });
      printf("RESULT exp=offset elements=%zu seconds=%.6f check=%.6e\n", o, t, checksum(y, n, 4097));
    }
    for (size_t m : {n, big}) {
      double t = best_of(5, [&] { scatter_read_k<<<grid, BS>>>(x, y, n, m); });
      printf("RESULT exp=random range_bytes=%zu seconds=%.6f check=%.6e\n", m * 4, t, checksum(y, n, 4097));
    }
    double t = best_of(5, [&] { scatter_index_k<<<grid, BS>>>(y, n, big); });
    printf("RESULT exp=random_index_only seconds=%.6f check=%.6e\n", t, checksum(y, n, 4097));
    cudaFree(x); cudaFree(y);
  }
  if (on("layout")) {
    size_t n = 1ul << (24 - small); unsigned grid = (unsigned)(n / BS);
    Particle *p = dev_alloc<Particle>(n);
    float *f[6]; for (auto &q : f) q = dev_alloc<float>(n);
    CK(cudaMemset(p, 0, n * sizeof(Particle))); for (auto q : f) CK(cudaMemset(q, 0, n * 4));
    double t;
    t = best_of(7, [&] { aos_one_k<<<grid, BS>>>(p, n, 0.5f); });
    printf("RESULT exp=layout kind=aos fields=2of8 seconds=%.6f\n", t);
    t = best_of(7, [&] { soa_one_k<<<grid, BS>>>(f[0], f[3], n, 0.5f); });
    printf("RESULT exp=layout kind=soa fields=2of8 seconds=%.6f\n", t);
    t = best_of(7, [&] { aos_all_k<<<grid, BS>>>(p, n, 0.5f); });
    printf("RESULT exp=layout kind=aos fields=6of8 seconds=%.6f\n", t);
    t = best_of(7, [&] { soa_all_k<<<grid, BS>>>(f[0], f[1], f[2], f[3], f[4], f[5], n, 0.5f); });
    printf("RESULT exp=layout kind=soa fields=6of8 seconds=%.6f\n", t);
    cudaFree(p); for (auto q : f) cudaFree(q);
  }
  if (on("hist")) {
    size_t n = 1ul << 26, threads = n / PER; unsigned grid = (unsigned)(threads / BS);
    uint8_t *d = dev_alloc<uint8_t>(n); unsigned *h = dev_alloc<unsigned>(NB);
    for (int constant = 0; constant < 2; constant++) {
      bytes_fill_k<<<(unsigned)(n / BS), BS>>>(d, n, constant); CK(cudaDeviceSynchronize());
      double t = best_of(5, [&] { CK(cudaMemset(h, 0, 256 * 4)); hist_global_k<<<grid, BS>>>(d, threads, h); });
      printf("RESULT exp=hist data=%s bins=global seconds=%.6f check=%.6e\n", constant ? "one_value" : "uniform", t, checksum(h, 256, 1));
      t = best_of(5, [&] { CK(cudaMemset(h, 0, 256 * 4)); hist_shared_k<<<grid, BS>>>(d, threads, h); });
      printf("RESULT exp=hist data=%s bins=shared seconds=%.6f check=%.6e\n", constant ? "one_value" : "uniform", t, checksum(h, 256, 1));
    }
    int na = 32768 >> small; const float box = 100.0f, scale = NB / (box * 1.7321f);
    std::vector<float> p(3 * (size_t)na); for (size_t i = 0; i < p.size(); i++) p[i] = box * unit_float(i + 5);
    float *dp = dev_alloc<float>(p.size()); CK(cudaMemcpy(dp, p.data(), p.size() * 4, cudaMemcpyHostToDevice));
    int bs = 128;
    double t = best_of(3, [&] { CK(cudaMemset(h, 0, NB * 4)); pdf_shared_k<<<(na + bs - 1) / bs, bs>>>(dp, na, scale, h); });
    std::vector<unsigned> hh(NB); CK(cudaMemcpy(hh.data(), h, NB * 4, cudaMemcpyDeviceToHost));
    double m = 0; for (int b = 0; b < NB; b++) m += (double)hh[b] * b;
    printf("RESULT exp=pdf bins=shared seconds=%.6f check=%.9e\n", t, m);
    t = best_of(3, [&] { CK(cudaMemset(h, 0, NB * 4)); pdf_global_k<<<(na + bs - 1) / bs, bs>>>(dp, na, scale, h); });
    CK(cudaMemcpy(hh.data(), h, NB * 4, cudaMemcpyDeviceToHost));
    m = 0; for (int b = 0; b < NB; b++) m += (double)hh[b] * b;
    printf("RESULT exp=pdf bins=global seconds=%.6f check=%.9e\n", t, m);
    cudaFree(d); cudaFree(h); cudaFree(dp);
  }
  if (on("ring")) {
    uint32_t words = 1u << 15; int gates = 1 << 14; unsigned grid = words / RBS;
    uint64_t *sw = dev_alloc<uint64_t>(words), *ono = dev_alloc<uint64_t>(words), *g = dev_alloc<uint64_t>((size_t)words * 64);
    auto chk = [&] { std::vector<uint64_t> a(words), b(words);
      CK(cudaMemcpy(a.data(), sw, words * 8, cudaMemcpyDeviceToHost)); CK(cudaMemcpy(b.data(), ono, words * 8, cudaMemcpyDeviceToHost));
      uint64_t S = 0, O = 0; for (uint32_t i = 0; i < words; i++) { S += a[i]; O += b[i]; }
      return (double)(S % 1000000007ull) + (double)(O % 1000003ull); };
    double t;
    t = best_of(3, [&] { ring_local_k<<<grid, RBS>>>(sw, ono, words, gates); });
    printf("RESULT exp=ring place=local seconds=%.6f check=%.12e\n", t, chk());
    t = best_of(3, [&] { ring_shared_k<<<grid, RBS>>>(sw, ono, words, gates); });
    printf("RESULT exp=ring place=shared seconds=%.6f check=%.12e\n", t, chk());
    t = best_of(3, [&] { ring_global_soa_k<<<grid, RBS>>>(sw, ono, words, gates, g); });
    printf("RESULT exp=ring place=global_interleaved seconds=%.6f check=%.12e\n", t, chk());
    t = best_of(3, [&] { ring_global_aos_k<<<grid, RBS>>>(sw, ono, words, gates, g); });
    printf("RESULT exp=ring place=global_per_thread seconds=%.6f check=%.12e\n", t, chk());
    cudaFree(sw); cudaFree(ono); cudaFree(g);
  }
  if (on("table")) {
    size_t n = 1ul << 24; unsigned grid = (unsigned)(n / BS);
    float tab[256]; for (int i = 0; i < 256; i++) tab[i] = (float)(i % 17);
    CK(cudaMemcpyToSymbol(ctab, tab, sizeof tab));
    float *dt = dev_alloc<float>(256), *y = dev_alloc<float>(n);
    CK(cudaMemcpy(dt, tab, sizeof tab, cudaMemcpyHostToDevice));
    double t = best_of(5, [&] { table_const_k<<<grid, BS>>>(y, n); });
    printf("RESULT exp=table place=constant seconds=%.6f check=%.6e\n", t, checksum(y, n, 4097));
    t = best_of(5, [&] { table_global_k<<<grid, BS>>>(y, n, dt); });
    printf("RESULT exp=table place=global seconds=%.6f check=%.6e\n", t, checksum(y, n, 4097));
    t = best_of(5, [&] { table_shared_k<<<grid, BS>>>(y, n, dt); });
    printf("RESULT exp=table place=shared seconds=%.6f check=%.6e\n", t, checksum(y, n, 4097));
    cudaFree(dt); cudaFree(y);
  }
  return 0;
}
