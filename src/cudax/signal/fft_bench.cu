// fft_bench.cu : cuFFT throughput on the GB10 for the cases of fft_common.h.
// Build: nvcc -O3 -std=c++17 -arch=sm_121 fft_bench.cu -lcufft -o fft_bench
// Run:   ./fft_bench all   -> CSV: lib,kind,shape,batch,plan_ms,ws_MB,min_ms,med_ms,gflops,GBps
#include <cufft.h>
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <chrono>
#include "fft_common.h"

#define CK(x) do { cudaError_t e = (x); if (e != cudaSuccess) { \
  fprintf(stderr, "CUDA %s at %d\n", cudaGetErrorString(e), __LINE__); exit(1);} } while (0)
#define CF(x) do { cufftResult r = (x); if (r != CUFFT_SUCCESS) { \
  fprintf(stderr, "cuFFT error %d at %d\n", (int)r, __LINE__); exit(1);} } while (0)

static double now_ms() {
  return std::chrono::duration<double, std::milli>(
    std::chrono::steady_clock::now().time_since_epoch()).count();
}

__global__ void fill(float *p, size_t n) {           // deterministic, non-trivial input
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x;
  if (i < n) p[i] = sinf(0.001f * (float)(i % 100003)) + 0.25f * cosf(0.37f * (float)(i % 977));
}

int main(int argc, char **argv) {
  std::string set = argc > 1 ? argv[1] : "all";
  int rounds = argc > 2 ? atoi(argv[2]) : 7;
  int ver; cufftGetVersion(&ver);
  printf("# cuFFT version %d, rounds %d\n", ver, rounds);
  printf("lib,kind,shape,batch,plan_ms,ws_MB,min_ms,med_ms,gflops,GBps\n");
  for (const FftCase &c : fft_cases(set)) {
    long pts = case_points(c) * c.batch;
    size_t ein = c.kind == "z2z" ? 16 : (c.kind == "r2c" ? 4 : 8);
    size_t eout = c.kind == "z2z" ? 16 : 8;
    long opts = c.kind == "r2c" ? (c.n[0] / 2 + 1) * c.batch : pts;   // r2c output length
    void *in, *out;
    CK(cudaMalloc(&in, pts * ein)); CK(cudaMalloc(&out, opts * eout));
    fill<<<(pts * ein / 4 + 255) / 256, 256>>>((float *)in, pts * ein / 4);
    CK(cudaDeviceSynchronize());

    cufftHandle plan; size_t ws = 0;
    int n[3] = {(int)c.n[0], (int)c.n[1], (int)c.n[2]};
    cufftType t = c.kind == "c2c" ? CUFFT_C2C : (c.kind == "r2c" ? CUFFT_R2C : CUFFT_Z2Z);
    double t0 = now_ms();
    CF(cufftCreate(&plan));
    CF(cufftMakePlanMany(plan, c.rank, n, nullptr, 1, 0, nullptr, 1, 0, t, (int)c.batch, &ws));
    CK(cudaDeviceSynchronize());
    double plan_ms = now_ms() - t0;

    auto exec = [&]() {
      if (t == CUFFT_C2C) CF(cufftExecC2C(plan, (cufftComplex *)in, (cufftComplex *)out, CUFFT_FORWARD));
      else if (t == CUFFT_R2C) CF(cufftExecR2C(plan, (cufftReal *)in, (cufftComplex *)out));
      else CF(cufftExecZ2Z(plan, (cufftDoubleComplex *)in, (cufftDoubleComplex *)out, CUFFT_FORWARD));
    };
    cudaEvent_t e0, e1; cudaEventCreate(&e0); cudaEventCreate(&e1);
    for (int i = 0; i < 3; i++) exec();
    cudaEventRecord(e0); exec(); cudaEventRecord(e1); CK(cudaEventSynchronize(e1));
    float one; cudaEventElapsedTime(&one, e0, e1);
    int reps = std::max(1, std::min(1000, (int)(20.0 / std::max(one, 1e-3f))));   // ~20 ms per round
    std::vector<double> ts;
    for (int r = 0; r < rounds; r++) {
      cudaEventRecord(e0);
      for (int i = 0; i < reps; i++) exec();
      cudaEventRecord(e1); CK(cudaEventSynchronize(e1));
      float ms; cudaEventElapsedTime(&ms, e0, e1); ts.push_back(ms / reps);
    }
    std::sort(ts.begin(), ts.end());
    double mn = ts[0], md = ts[ts.size() / 2];
    double bytes = (double)pts * ein + (double)opts * eout;   // one read, one write
    printf("cufft,%s,%s,%ld,%.3f,%.1f,%.5f,%.5f,%.1f,%.1f\n", c.kind.c_str(), case_name(c).c_str(),
           c.batch, plan_ms, ws / 1048576.0, mn, md, case_flops(c) / mn * 1e-6, bytes / mn * 1e-6);
    fflush(stdout);
    cufftDestroy(plan); cudaFree(in); cudaFree(out);
    cudaEventDestroy(e0); cudaEventDestroy(e1);
  }
  return 0;
}
