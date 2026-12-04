// cuDNN 9 (pip nvidia-cudnn-cu13): ReLU forward on 1024 values through the legacy ops API
#include <cstdio>
#include <vector>
#include <cudnn.h>
int main() {
  cudnnHandle_t h; if (cudnnCreate(&h)) { printf("cuDNN FAIL create\n"); return 1; }
  const int n = 1024; std::vector<float> x(n); for (int i = 0; i < n; i++) x[i] = i - 512.f;
  float *d; cudaMalloc(&d, n*4); cudaMemcpy(d, x.data(), n*4, cudaMemcpyHostToDevice);
  cudnnTensorDescriptor_t t; cudnnCreateTensorDescriptor(&t); cudnnSetTensor4dDescriptor(t, CUDNN_TENSOR_NCHW, CUDNN_DATA_FLOAT, 1, 1, 1, n);
  cudnnActivationDescriptor_t a; cudnnCreateActivationDescriptor(&a); cudnnSetActivationDescriptor(a, CUDNN_ACTIVATION_RELU, CUDNN_NOT_PROPAGATE_NAN, 0);
  float al = 1, be = 0; cudnnStatus_t s = cudnnActivationForward(h, a, &al, t, d, &be, t, d);
  cudaMemcpy(x.data(), d, n*4, cudaMemcpyDeviceToHost); bool ok = s == 0 && x[0] == 0 && x[1000] == 488;
  printf("cuDNN %s v%zu relu y[0]=%g y[1000]=%g\n", ok ? "PASS" : "FAIL", cudnnGetVersion(), x[0], x[1000]); return !ok;
}
