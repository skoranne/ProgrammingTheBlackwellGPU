// nccl_1rank.cu : what a single-GPU NCCL communicator costs on the GB10.
// ncclCommInitAll with one device, then AllReduce(sum, float) in place and out of place for 4 B .. 1 GiB,
// against cudaMemcpyAsync device-to-device of the same size.  Times from CUDA events, 20 calls per sample,
// minimum of 5 samples.  Build: nvcc -O2 -arch=sm_121 nccl_1rank.cu -I$SP/nvidia/nccl/include
//   -L$SP/nvidia/nccl/lib -l:libnccl.so.2 -Xlinker -rpath=$SP/nvidia/nccl/lib -o nccl_1rank
#include <chrono>
#include <cstdio>
#include <cuda_runtime.h>
#include <nccl.h>
#define CK(x) do { cudaError_t e = (x); if (e != cudaSuccess) { printf("CUDA %s line %d\n", cudaGetErrorString(e), __LINE__); return 1; } } while (0)
#define NK(x) do { ncclResult_t r = (x); if (r != ncclSuccess) { printf("NCCL %s line %d\n", ncclGetErrorString(r), __LINE__); return 1; } } while (0)

int main() {
  int dev = 0, ver;
  ncclComm_t comm;
  auto t0 = std::chrono::steady_clock::now();
  NK(ncclCommInitAll(&comm, 1, &dev));
  double tinit = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
  ncclGetVersion(&ver);
  printf("# NCCL %d, ncclCommInitAll(1 device) %.4f s\n", ver, tinit);
  const size_t maxb = (size_t)1 << 30;
  float *a, *b;
  CK(cudaMalloc(&a, maxb)); CK(cudaMalloc(&b, maxb));
  CK(cudaMemset(a, 0, maxb)); CK(cudaMemset(b, 0, maxb));
  cudaStream_t s; CK(cudaStreamCreate(&s));
  cudaEvent_t e0, e1; cudaEventCreate(&e0); cudaEventCreate(&e1);
  printf("# op bytes us_per_call GB_per_s(bytes/time)\n");
  for (size_t bytes = 4; bytes <= maxb; bytes *= 4) {
    size_t n = bytes / 4;
    int iters = bytes <= (1 << 24) ? 20 : 5;
    for (int op = 0; op < 3; op++) {
      float best = 1e30f;
      for (int r = 0; r < 6; r++) {           // first sample is warm-up
        CK(cudaEventRecord(e0, s));
        for (int k = 0; k < iters; k++) {
          if (op == 0) NK(ncclAllReduce(a, a, n, ncclFloat, ncclSum, comm, s));
          else if (op == 1) NK(ncclAllReduce(a, b, n, ncclFloat, ncclSum, comm, s));
          else CK(cudaMemcpyAsync(b, a, bytes, cudaMemcpyDeviceToDevice, s));
        }
        CK(cudaEventRecord(e1, s)); CK(cudaEventSynchronize(e1));
        float ms; cudaEventElapsedTime(&ms, e0, e1);
        if (r > 0 && ms < best) best = ms;
      }
      double us = 1e3 * best / iters;
      const char *nm[] = {"allreduce_inplace", "allreduce_outofplace", "memcpy_d2d"};
      printf("%s %zu %.3f %.2f\n", nm[op], bytes, us, bytes / us / 1e3);
    }
  }
  ncclCommDestroy(comm);
  return 0;
}
