// sar_fft.cu : SAR range compression (Chapter "Synthetic Aperture Radar") by the FFT route,
// four ways on the GB10:
//   direct  : time-domain correlation, one thread per output, chirp in shared memory
//   cufft3  : cuFFT forward (batched), point-wise multiply kernel, cuFFT inverse
//   cufftcb : cuFFT forward with an LTO store callback doing the multiply, cuFFT inverse
//   dx      : one cuFFTDx kernel: block FFT, multiply, inverse block FFT, all on chip
// Build: see build.sh (needs sar_cb.fatbin and the MathDx headers)
// Run:   ./sar_fft <lines> [rounds]   -> CSV: variant,lines,N,M,min_ms,med_ms,rel_err
#include <cufft.h>
#include <cufftXt.h>
#include <cufftdx.hpp>
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <complex>
#include <vector>
#include <algorithm>
#include <fstream>
#include <iterator>

#define CK(x) do { cudaError_t e = (x); if (e != cudaSuccess) { \
  fprintf(stderr, "CUDA %s at %d\n", cudaGetErrorString(e), __LINE__); exit(1);} } while (0)
#define CF(x) do { cufftResult r = (x); if (r != CUFFT_SUCCESS) { \
  fprintf(stderr, "cuFFT error %d at %d\n", (int)r, __LINE__); exit(1);} } while (0)

constexpr int N = 4096;   // samples per range line
constexpr int M = 256;    // chirp taps
struct CbInfo { const cufftComplex *filt; unsigned long long n; };

// ---- direct correlation y[i] = sum_t x[i+t] conj(h[t]), i = 0..N-M ------------------
__global__ void direct_kernel(const float2 *x, const float2 *h, float2 *y) {
  __shared__ float2 hs[M];
  for (int t = threadIdx.x; t < M; t += blockDim.x) hs[t] = h[t];
  __syncthreads();
  int line = blockIdx.y, i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i > N - M) return;
  const float2 *xl = x + (size_t)line * N + i;
  float re = 0.f, im = 0.f;
  for (int t = 0; t < M; t++) {
    float2 a = xl[t], b = hs[t];
    re += a.x * b.x + a.y * b.y;          // a * conj(b)
    im += a.y * b.x - a.x * b.y;
  }
  y[(size_t)line * N + i] = make_float2(re, im);
}

// ---- point-wise multiply for the three-kernel cuFFT route ---------------------------
__global__ void mul_kernel(float2 *X, const float2 *F, size_t total) {
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
  if (i < total) {
    float2 x = X[i], f = F[i % N];
    X[i] = make_float2(x.x * f.x - x.y * f.y, x.x * f.y + x.y * f.x);
  }
}

// ---- cuFFTDx: whole matched filter in one kernel ------------------------------------
using namespace cufftdx;
using FFTBase = decltype(Size<N>() + Precision<float>() + Type<fft_type::c2c>() + Block() + SM<1210>());
using FFT  = decltype(FFTBase() + Direction<fft_direction::forward>());
using IFFT = decltype(FFTBase() + Direction<fft_direction::inverse>() +
                      ElementsPerThread<FFT::elements_per_thread>() + FFTsPerBlock<FFT::ffts_per_block>());
using cplx = typename FFT::value_type;

__global__ __launch_bounds__(FFT::max_threads_per_block)
void dx_kernel(const cplx *x, const cplx *F, cplx *y, int lines) {
  extern __shared__ __align__(16) unsigned char smem[];
  cplx v[FFT::storage_size];
  const int line = blockIdx.x * FFT::ffts_per_block + threadIdx.y;
  if (line >= lines) return;       // (lines is a multiple of ffts_per_block here)
  const cplx *xl = x + (size_t)line * N;
  int idx = threadIdx.x;
  for (int i = 0; i < FFT::elements_per_thread; i++) { v[i] = xl[idx]; idx += FFT::stride; }
  FFT().execute(v, smem);
  idx = threadIdx.x;               // c2c output: same strided layout as the input
  for (int i = 0; i < FFT::elements_per_thread; i++) {
    cplx f = F[idx], a = v[i];
    v[i] = cplx{a.x * f.x - a.y * f.y, a.x * f.y + a.y * f.x};
    idx += FFT::stride;
  }
  IFFT().execute(v, smem);
  cplx *yl = y + (size_t)line * N;
  idx = threadIdx.x;
  for (int i = 0; i < FFT::elements_per_thread; i++) { yl[idx] = v[i]; idx += FFT::stride; }
}

// ---- synthetic raw data: point targets = delayed chirps + noise ---------------------
static void make_data(std::vector<float2> &x, std::vector<float2> &h, int lines) {
  for (int t = 0; t < M; t++) {
    double ph = M_PI * 0.9 / M * (t - M / 2.0) * (t - M / 2.0);
    h[t] = make_float2((float)cos(ph), (float)sin(ph));
  }
  unsigned long long s = 88172645463325252ULL;
  auto rnd = [&]() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return (double)(s >> 11) / 9007199254740992.0 - 0.5; };
  for (int l = 0; l < lines; l++) {
    float2 *xl = &x[(size_t)l * N];
    for (int i = 0; i < N; i++) xl[i] = make_float2((float)(0.1 * rnd()), (float)(0.1 * rnd()));
    for (int k = 0; k < 3; k++) {                       // three targets per line
      int d = (int)((k * 1237 + l * 31) % (N - M));
      double a = 1.0 + k;
      for (int t = 0; t < M; t++) { xl[d + t].x += (float)(a * h[t].x); xl[d + t].y += (float)(a * h[t].y); }
    }
  }
}

int main(int argc, char **argv) {
  int lines = argc > 1 ? atoi(argv[1]) : 1024;
  int rounds = argc > 2 ? atoi(argv[2]) : 7;
  size_t total = (size_t)lines * N;
  std::vector<float2> hx(total), hh(M), hy(total);
  make_data(hx, hh, lines);

  float2 *x, *y, *w, *h, *F;
  CK(cudaMalloc(&x, total * 8)); CK(cudaMalloc(&y, total * 8)); CK(cudaMalloc(&w, total * 8));
  CK(cudaMalloc(&h, M * 8)); CK(cudaMalloc(&F, N * 8));
  CK(cudaMemcpy(x, hx.data(), total * 8, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(h, hh.data(), M * 8, cudaMemcpyHostToDevice));

  // filter F = conj(FFT(h zero-padded)) / N, computed once on the GPU
  {
    std::vector<float2> hp(N, make_float2(0, 0)); std::copy(hh.begin(), hh.end(), hp.begin());
    CK(cudaMemcpy(F, hp.data(), N * 8, cudaMemcpyHostToDevice));
    cufftHandle p; CF(cufftPlan1d(&p, N, CUFFT_C2C, 1));
    CF(cufftExecC2C(p, (cufftComplex *)F, (cufftComplex *)F, CUFFT_FORWARD)); cufftDestroy(p);
    CK(cudaMemcpy(hp.data(), F, N * 8, cudaMemcpyDeviceToHost));
    for (auto &c : hp) c = make_float2(c.x / N, -c.y / N);
    CK(cudaMemcpy(F, hp.data(), N * 8, cudaMemcpyHostToDevice));
  }

  // plans: plain forward/inverse, and a forward plan with the LTO store callback
  cufftHandle pf, pi, pcb; size_t ws;
  CF(cufftPlan1d(&pf, N, CUFFT_C2C, lines)); CF(cufftPlan1d(&pi, N, CUFFT_C2C, lines));
  CbInfo ci{(const cufftComplex *)F, (unsigned long long)N}, *dci;
  CK(cudaMalloc(&dci, sizeof(CbInfo))); CK(cudaMemcpy(dci, &ci, sizeof ci, cudaMemcpyHostToDevice));
  std::ifstream fb("sar_cb.fatbin", std::ios::binary);
  std::vector<char> fat((std::istreambuf_iterator<char>(fb)), std::istreambuf_iterator<char>());
  CF(cufftCreate(&pcb));
  void *cinfo = dci;
  CF(cufftXtSetJITCallback(pcb, "sar_store_cb", fat.data(), fat.size(), CUFFT_CB_ST_COMPLEX, &cinfo));
  int n1[1] = {N};
  CF(cufftMakePlanMany(pcb, 1, n1, nullptr, 1, N, nullptr, 1, N, CUFFT_C2C, lines, &ws));

  CK(cudaFuncSetAttribute(dx_kernel, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)FFT::shared_memory_size));
  printf("# cuFFTDx %d: N=%d ept=%u ffts_per_block=%u block=(%u,%u) smem=%u B; cuFFT %d\n", CUFFTDX_VERSION, N,
         FFT::elements_per_thread, FFT::ffts_per_block, FFT::block_dim.x, FFT::block_dim.y,
         (unsigned)FFT::shared_memory_size, CUFFT_VERSION);

  auto run = [&](const char *v) {
    std::string s(v);
    if (s == "direct") {
      dim3 g((N - M + 1 + 255) / 256, lines);
      direct_kernel<<<g, 256>>>(x, h, y);
    } else if (s == "cufft3") {
      CF(cufftExecC2C(pf, (cufftComplex *)x, (cufftComplex *)w, CUFFT_FORWARD));
      mul_kernel<<<(total + 255) / 256, 256>>>(w, F, total);
      CF(cufftExecC2C(pi, (cufftComplex *)w, (cufftComplex *)y, CUFFT_INVERSE));
    } else if (s == "cufftcb") {
      CF(cufftExecC2C(pcb, (cufftComplex *)x, (cufftComplex *)w, CUFFT_FORWARD));
      CF(cufftExecC2C(pi, (cufftComplex *)w, (cufftComplex *)y, CUFFT_INVERSE));
    } else {
      dx_kernel<<<lines / FFT::ffts_per_block, FFT::block_dim, FFT::shared_memory_size>>>(
        (const cplx *)x, (const cplx *)F, (cplx *)y, lines);
    }
  };

  // reference: direct correlation in double for a few lines
  const int chk = 4;
  std::vector<std::complex<double>> ref((size_t)chk * N);
  for (int l = 0; l < chk; l++)
    for (int i = 0; i <= N - M; i++) {
      std::complex<double> acc = 0;
      for (int t = 0; t < M; t++) {
        float2 a = hx[(size_t)l * N + i + t], b = hh[t];
        acc += std::complex<double>(a.x, a.y) * std::conj(std::complex<double>(b.x, b.y));
      }
      ref[(size_t)l * N + i] = acc;
    }

  printf("variant,lines,N,M,min_ms,med_ms,rel_err\n");
  const char *vars[] = {"direct", "cufft3", "cufftcb", "dx"};
  std::vector<std::vector<double>> ts(4);
  std::vector<double> err(4);
  cudaEvent_t e0, e1; cudaEventCreate(&e0); cudaEventCreate(&e1);
  for (int v = 0; v < 4; v++) {                 // correctness + warm-up
    CK(cudaMemset(y, 0, total * 8));
    run(vars[v]); run(vars[v]); CK(cudaDeviceSynchronize());
    CK(cudaMemcpy(hy.data(), y, (size_t)chk * N * 8, cudaMemcpyDeviceToHost));
    double num = 0, den = 0;
    for (int l = 0; l < chk; l++)
      for (int i = 0; i <= N - M; i++) {
        std::complex<double> g(hy[(size_t)l * N + i].x, hy[(size_t)l * N + i].y), r = ref[(size_t)l * N + i];
        num += std::norm(g - r); den += std::norm(r);
      }
    err[v] = sqrt(num / den);
  }
  const int reps = 20;
  for (int r = 0; r < rounds; r++)              // rounds interleave the variants
    for (int v = 0; v < 4; v++) {
      cudaEventRecord(e0);
      for (int i = 0; i < reps; i++) run(vars[v]);
      cudaEventRecord(e1); CK(cudaEventSynchronize(e1));
      float ms; cudaEventElapsedTime(&ms, e0, e1); ts[v].push_back(ms / reps);
    }
  for (int v = 0; v < 4; v++) {
    std::sort(ts[v].begin(), ts[v].end());
    printf("%s,%d,%d,%d,%.4f,%.4f,%.2e\n", vars[v], lines, N, M, ts[v][0], ts[v][ts[v].size() / 2], err[v]);
  }
  return 0;
}
