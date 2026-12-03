// firstlaunch.cpp : what the first launch of a kernel costs (module load and,
// when the binary has no code for this GPU, compilation of its PTX by the driver).
// Build: nvcc -O3 -std=c++11 -x cu firstlaunch.cpp -o firstlaunch [-arch=sm_121]
#include <chrono>
#include <cstdio>
#include <cuda_runtime.h>
static double now() { using namespace std::chrono; return duration<double>(steady_clock::now().time_since_epoch()).count(); }
__global__ void k(float *a, int n) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) { float x = a[i]; for (int j = 0; j < 8; j++) x = x * 1.0001f + sinf(x) * 1e-3f; a[i] = x; }
}
int main() {
  double t0 = now();
  cudaFree(0);                                   // create the context
  double t1 = now();
  float *a; cudaMalloc(&a, 1 << 20); cudaMemset(a, 0, 1 << 20);
  double t2 = now();
  k<<<1, 32>>>(a, 32); cudaDeviceSynchronize();  // first launch
  double t3 = now();
  k<<<1, 32>>>(a, 32); cudaDeviceSynchronize();  // second launch
  double t4 = now();
  printf("RESULT context=%.6f alloc=%.6f first_launch=%.6f second_launch=%.6f\n", t1 - t0, t2 - t1, t3 - t2, t4 - t3);
  return 0;
}
