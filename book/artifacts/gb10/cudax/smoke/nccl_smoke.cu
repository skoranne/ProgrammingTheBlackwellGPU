// NCCL (pip nvidia-nccl-cu13): single-GPU communicator, AllReduce(sum) of 1024 floats (a 1-rank collective)
#include <cstdio>
#include <vector>
#include <nccl.h>
int main() {
  ncclComm_t c; int dev = 0; ncclResult_t r = ncclCommInitAll(&c, 1, &dev); int v; ncclGetVersion(&v);
  float *d; cudaMalloc(&d, 4096); std::vector<float> h(1024, 3.f); cudaMemcpy(d, h.data(), 4096, cudaMemcpyHostToDevice);
  r = (ncclResult_t)(r | ncclAllReduce(d, d, 1024, ncclFloat, ncclSum, c, 0)); cudaDeviceSynchronize(); cudaMemcpy(h.data(), d, 4096, cudaMemcpyDeviceToHost);
  printf("NCCL %s v%d 1-rank AllReduce y[5]=%g\n", r == ncclSuccess && h[5] == 3 ? "PASS" : "FAIL", v, h[5]); ncclCommDestroy(c); return 0;
}
