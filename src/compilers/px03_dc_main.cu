// px03_dc_main.cu : separate compilation, part 1 (the kernel).  It calls a
// device function that is defined in another translation unit (px03_dc_lib.cu).
// Build: nvcc -O3 -dc px03_dc_main.cu px03_dc_lib.cu ; nvcc px03_dc_main.o px03_dc_lib.o -o px03_dc
#include <cstdio>
#include <cuda_runtime.h>
__device__ float poly(float x);           // defined in px03_dc_lib.cu
__global__ void apply(float *a, int n) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) a[i] = poly(a[i]);
}
int main() {
  int n = 1024;
  float *a;
  cudaMallocManaged(&a, n * sizeof(float));
  for (int i = 0; i < n; i++) a[i] = (float)i;
  apply<<<(n + 127) / 128, 128>>>(a, n);
  cudaDeviceSynchronize();
  printf("poly(3) = %g\n", a[3]);
  return 0;
}
