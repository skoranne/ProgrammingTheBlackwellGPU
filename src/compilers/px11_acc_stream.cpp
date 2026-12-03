// px11_acc_stream.cpp : an OpenACC async queue and a cuBLAS call on one stream.
// Build : nvc++ -O3 -acc=gpu -cudalib=cublas px11_acc_stream.cpp -o px11_acc_stream
// Run   : ./px11_acc_stream shared | separate [n]
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <cublas_v2.h>
#include <cuda_runtime.h>
#include <openacc.h>

int main(int argc, char **argv) {
  const bool shared = !(argc > 1 && !strcmp(argv[1], "separate"));
  const int n = argc > 2 ? atoi(argv[2]) : 1 << 20;
  const int R = 20;  // x <- 2 (x + 1), twenty times, exact in single precision
  std::vector<float> v(n, 0.0f);
  float *a = v.data();
  cublasHandle_t hd;
  cublasCreate(&hd);
  const float two = 2.0f;
  long bad = 0;
  float expect = 0;
  for (int r = 0; r < R; r++) expect = 2.0f * (expect + 1.0f);
#pragma acc data copy(a[0 : n])
  {
    float *da = (float *)acc_deviceptr(a);
    cudaStream_t q1 = (cudaStream_t)acc_get_cuda_stream(1);
    cudaStream_t other;
    cudaStreamCreate(&other);
    cublasSetStream(hd, shared ? q1 : other);
    printf("stream of OpenACC queue 1: %p, stream given to cuBLAS: %p\n", (void *)q1,
           (void *)(shared ? q1 : other));
    for (int r = 0; r < R; r++) {
#pragma acc parallel loop async(1) present(a[0 : n])
      for (int i = 0; i < n; i++) a[i] += 1.0f;      // OpenACC kernel, queue 1
      cublasSscal(hd, n, &two, da, 1);               // cuBLAS kernel, no wait in between
    }
#pragma acc wait(1)
    cudaStreamSynchronize(other);
  }
  for (int i = 0; i < n; i++) bad += (a[i] != expect);
  printf("RESULT kernel=acc_stream_%s wrong=%ld of %d  a[0]=%.1f a[n-1]=%.1f expected=%.1f\n",
         shared ? "shared" : "separate", bad, n, a[0], a[n - 1], expect);
  cublasDestroy(hd);
  return 0;
}
