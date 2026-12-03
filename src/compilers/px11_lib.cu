// px11_lib.cu : a small CUDA C++ library with a C interface, to be called
// from Julia (ccall) and from Fortran (bind(C)).
// Build : nvcc -O3 -arch=sm_121 -shared -Xcompiler -fPIC px11_lib.cu -o libpx11.so -lcuda
//         (object for static linking: nvcc -O3 -arch=sm_121 -c px11_lib.cu)
#include <cuda.h>
#include <cuda_runtime.h>

__global__ void scale_k(float *a, long n, float s) {
  long i = (long)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) a[i] *= s;
}

extern "C" {
// the driver context that is current on the calling thread
void *px11_context() {
  CUcontext c = nullptr;
  cuCtxGetCurrent(&c);
  return (void *)c;
}
// 0 unregistered, 1 host, 2 device, 3 managed
int px11_pointer_type(const void *p) {
  cudaPointerAttributes at;
  if (cudaPointerGetAttributes(&at, p) != cudaSuccess) return -1;
  return (int)at.type;
}
// a[i] *= s on the device; stream may be null (the default stream).
// Returns the CUDA error code of the launch; does not wait.
int px11_scale(float *a, long n, float s, void *stream) {
  const int bs = 256;
  scale_k<<<(unsigned)((n + bs - 1) / bs), bs, 0, (cudaStream_t)stream>>>(a, n, s);
  return (int)cudaGetLastError();
}
// Fortran-friendly variant: all arguments by reference, default stream
void px11_scale_f(float *a, const long *n, const float *s) {
  px11_scale(a, *n, *s, nullptr);
}
// a stream created by the library (CUDA runtime), returned as an opaque handle
void *px11_new_stream() {
  cudaStream_t s = nullptr;
  cudaStreamCreate(&s);
  return (void *)s;
}
int px11_sync() { return (int)cudaDeviceSynchronize(); }
}
