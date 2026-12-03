// px03_stub.cu : the smallest program with a kernel launch, used to look at
// what cudafe++ generates.  Build: nvcc -O3 -std=c++11 -keep px03_stub.cu -o px03_stub
#include <cstdio>
#include <cuda_runtime.h>
__global__ void axpy(float a, const float *x, float *y, int n) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) y[i] = a * x[i] + y[i];
}
int main() {
  int n = 1 << 20;
  float *x, *y;
  cudaMalloc(&x, n * sizeof(float));
  cudaMalloc(&y, n * sizeof(float));
  axpy<<<(n + 255) / 256, 256>>>(2.0f, x, y, n);
  cudaError_t e = cudaGetLastError();           // error of the launch itself
  if (e == cudaSuccess) e = cudaDeviceSynchronize();
  printf("launch: %s\n", cudaGetErrorString(e));
  return e != cudaSuccess;
}
