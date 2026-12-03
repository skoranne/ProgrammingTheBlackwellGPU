// px11_dp_sgemm.cpp : SGEMM through cuBLAS from a directive program.  The
// arrays are mapped to the device by OpenMP (or OpenACC); the device address
// the runtime chose is handed to cublasSgemm.
// OpenMP  : nvc++ -O3 -mp=gpu  -cudalib=cublas px11_dp_sgemm.cpp -o px11_omp_sgemm
// OpenACC : nvc++ -O3 -acc=gpu -cudalib=cublas px11_dp_sgemm.cpp -o px11_acc_sgemm
#include <chrono>
#include <cstdio>
#include <vector>
#include <cublas_v2.h>
#include <cuda_runtime.h>
#ifdef _OPENACC
#include <openacc.h>
#else
#include <omp.h>
#endif

static double now() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}

int main() {
  const int n = 1536;
  const size_t nn = (size_t)n * n;
  std::vector<float> A(nn), B(nn), C(nn);
  for (size_t i = 0; i < nn; i++) {
    A[i] = (float)((i * 2654435761u) % 1000) * 1e-3f - 0.5f;
    B[i] = (float)((i * 40503u) % 1000) * 1e-3f - 0.5f;
  }
  float *pa = A.data(), *pb = B.data(), *pc = C.data();
  cublasHandle_t hd;
  if (cublasCreate(&hd) != CUBLAS_STATUS_SUCCESS) return 3;
  const float one = 1, zero = 0;
  double best = 1e300;
  float *da = nullptr, *db = nullptr, *dc = nullptr;
#ifdef _OPENACC
#pragma acc data copyin(pa[0 : nn], pb[0 : nn]) copyout(pc[0 : nn])
  {
    da = (float *)acc_deviceptr(pa);
    db = (float *)acc_deviceptr(pb);
    dc = (float *)acc_deviceptr(pc);
#else
#pragma omp target data map(to : pa[0 : nn], pb[0 : nn]) map(from : pc[0 : nn])
  {
    int dev = omp_get_default_device();
    da = (float *)omp_get_mapped_ptr(pa, dev);
    db = (float *)omp_get_mapped_ptr(pb, dev);
    dc = (float *)omp_get_mapped_ptr(pc, dev);
#endif
    for (int rep = 0; rep < 6; rep++) {
      double t = now();
      // row-major C = A*B is column-major C' = B'*A'
      cublasSgemm(hd, CUBLAS_OP_N, CUBLAS_OP_N, n, n, n, &one, db, n, da, n,
                  &zero, dc, n);
      cudaDeviceSynchronize();
      t = now() - t;
      if (rep > 0 && t < best) best = t;
    }
    // one row of C recomputed by a directive loop on the same device data
    double dev_row0 = 0;
#ifdef _OPENACC
#pragma acc parallel loop reduction(+ : dev_row0) present(pc[0 : nn])
#else
#pragma omp target teams distribute parallel for reduction(+ : dev_row0)
#endif
    for (int j = 0; j < n; j++) dev_row0 += pc[j];
    printf("host %p -> device %p (A)   host %p -> device %p (C)\n",
           (void *)pa, (void *)da, (void *)pc, (void *)dc);
    printf("sum of row 0 of C computed on the device by the directive loop: %.6f\n", dev_row0);
  }
  double chk = 0, row0 = 0;
  for (int i = 0; i < n; i += 61) chk += C[(size_t)i * n];
  for (int j = 0; j < n; j++) row0 += C[j];
  // reference for C[0][0]
  double ref = 0;
  for (int k = 0; k < n; k++) ref += (double)A[k] * B[(size_t)k * n];
  printf("sum of row 0 after copy-out: %.6f   C[0][0]=%.6f reference=%.6f\n", row0, C[0], ref);
#ifdef _OPENACC
  printf("RESULT kernel=acc_cublas_sgemm seconds=%.6f check=%.6e\n", best, chk);
#else
  printf("RESULT kernel=omp_cublas_sgemm seconds=%.6f check=%.6e\n", best, chk);
#endif
  cublasDestroy(hd);
  return 0;
}
