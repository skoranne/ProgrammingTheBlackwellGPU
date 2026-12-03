// px11_mix.cu : a C++ main with a CUDA kernel (nvcc) that calls a Fortran
// routine containing DO CONCURRENT (nvfortran -stdpar=gpu) on the same array.
// Build : nvcc -O3 -c px11_mix.cu -o px11_mix.o
//         nvfortran -O3 -stdpar=gpu -c px11_dc.f90
//         nvfortran -stdpar=gpu -Mnomain px11_mix.o px11_dc.o -c++libs \
//                   -L/usr/local/cuda/lib64 -lcudart -lcuda -o px11_mix
// Run   : ./px11_mix managed | device | host
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cuda.h>
#include <cuda_runtime.h>

extern "C" void dc_axpb(float *a, int64_t n, float s, float t);

__global__ void add_index(float *a, int64_t n) {
  int64_t i = (int64_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) a[i] += (float)(i & 1023);
}

static double now() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}
static void ck(const char *what) {
  cudaError_t e = cudaGetLastError();
  if (e != cudaSuccess) printf("CUDA error after %s: %s\n", what, cudaGetErrorString(e));
}
static void report(const char *what) {
  CUcontext c = nullptr;
  cuCtxGetCurrent(&c);
  size_t fr = 0, tot = 0;
  cudaMemGetInfo(&fr, &tot);
  printf("%-28s context=%p  free=%.1f MB\n", what, (void *)c, fr / 1048576.0);
}

int main(int argc, char **argv) {
  const char *mode = argc > 1 ? argv[1] : "managed";
  const int64_t n = 1LL << 26;  // 256 MB of float
  const size_t bytes = (size_t)n * sizeof(float);
  cudaFree(0);  // create the context
  report("after context creation");
  float *a = nullptr;
  if (!strcmp(mode, "managed")) cudaMallocManaged(&a, bytes);
  else if (!strcmp(mode, "device")) cudaMalloc(&a, bytes);
  else a = (float *)malloc(bytes);
  cudaPointerAttributes at;
  cudaPointerGetAttributes(&at, a);
  printf("mode=%s pointer=%p type=%d (0 unregistered, 1 host, 2 device, 3 managed)\n",
         mode, (void *)a, (int)at.type);
  if (strcmp(mode, "device")) memset(a, 0, bytes);  // host writes zeros
  else cudaMemset(a, 0, bytes);
  report("after allocation");

  const int bs = 256;
  const unsigned grid = (unsigned)((n + bs - 1) / bs);
  double t0 = now();
  if (strcmp(mode, "host")) {
    add_index<<<grid, bs>>>(a, n);  // nvcc kernel:  a[i] = i mod 1024
    ck("launch 1");
    cudaDeviceSynchronize();
  } else {
    for (int64_t i = 0; i < n; i++) a[i] += (float)(i & 1023);
  }
  double t1 = now();
  report("after the nvcc kernel");
  dc_axpb(a, n, 2.0f, 1.0f);  // nvfortran kernel: a[i] = 2 a[i] + 1
  double t2 = now();
  report("after the Fortran call");
  dc_axpb(a, n, 1.0f, 0.0f);  // second call, identity
  double t3 = now();
  if (strcmp(mode, "host")) {
    add_index<<<grid, bs>>>(a, n);  // a[i] = 3 (i mod 1024) + 1
    ck("launch 2");
    cudaDeviceSynchronize();
  } else {
    for (int64_t i = 0; i < n; i++) a[i] += (float)(i & 1023);
  }
  double t4 = now();
  report("after the second nvcc kernel");

  float *h = a;
  if (!strcmp(mode, "device")) {
    h = (float *)malloc(bytes);
    cudaMemcpy(h, a, bytes, cudaMemcpyDeviceToHost);
  }
  int64_t bad = 0;
  for (int64_t i = 0; i < n; i++) bad += (h[i] != 3.0f * (float)(i & 1023) + 1.0f);
  printf("first step %.6f s, Fortran call %.6f s, second Fortran call %.6f s, last step %.6f s\n",
         t1 - t0, t2 - t1, t3 - t2, t4 - t3);
  printf("RESULT kernel=mix_%s wrong=%lld of %lld  a[5]=%.1f a[n-1]=%.1f\n", mode,
         (long long)bad, (long long)n, h[5], h[n - 1]);
  return bad != 0;
}
