// cudnn_conv.cu: one 3x3 convolution layer (N=32, C=K=128, 56x56, pad 1) forward with cuDNN 9 (legacy API),
// FP32 NCHW against FP16 NHWC (tensor cores), with the algorithm chosen by cudnnFindConvolutionForwardAlgorithm.
// Build: nvcc -O3 -arch=sm_121 -std=c++17 cudnn_conv.cu -lcudnn -o cudnn_conv   (system cuDNN 9.28)
#include "dense_common.h"
#include <cudnn.h>
#include <cuda_fp16.h>
#define CD(x) do { cudnnStatus_t s_ = (x); if (s_ != CUDNN_STATUS_SUCCESS) { \
  fprintf(stderr, "cuDNN %s at %s:%d\n", cudnnGetErrorString(s_), __FILE__, __LINE__); exit(1); } } while (0)

__global__ void cvt(const double* x, void* y, size_t n, int half) {
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; if (i >= n) return;
  if (half) ((__half*)y)[i] = __double2half(x[i]); else ((float*)y)[i] = (float)x[i];
}

int main(int argc, char** argv) {
  int rounds = argc > 1 ? atoi(argv[1]) : 5;
  const int N = 32, C = 128, K = 128, H = 56, W = 56, R = 3, S = 3;
  cudnnHandle_t h; CD(cudnnCreate(&h));
  printf("# cuDNN %zu conv fwd N=%d C=%d K=%d %dx%d 3x3 pad 1, rounds %d\n", cudnnGetVersion(), N, C, K, H, W, rounds);
  printf("variant algo min_ms med_ms TFLOPS_best ws_MB\n");
  double flops = 2.0 * N * K * H * W * C * R * S;
  size_t nx = (size_t)N * C * H * W, nw = (size_t)K * C * R * S, ny = (size_t)N * K * H * W;
  double* tmp; CK(cudaMalloc(&tmp, nx * 8));
  for (int half = 0; half < 2; half++) {
    size_t es = half ? 2 : 4; cudnnDataType_t dt = half ? CUDNN_DATA_HALF : CUDNN_DATA_FLOAT;
    cudnnTensorFormat_t fmt = half ? CUDNN_TENSOR_NHWC : CUDNN_TENSOR_NCHW;
    void *x, *w, *y; CK(cudaMalloc(&x, nx * es)); CK(cudaMalloc(&w, nw * es)); CK(cudaMalloc(&y, ny * es));
    fill_dev(tmp, nx, 41); cvt<<<(unsigned)((nx + 255) / 256), 256>>>(tmp, x, nx, half);
    fill_dev(tmp, nw, 42); cvt<<<(unsigned)((nw + 255) / 256), 256>>>(tmp, w, nw, half);
    cudnnTensorDescriptor_t xd, yd; cudnnFilterDescriptor_t wd; cudnnConvolutionDescriptor_t cd;
    CD(cudnnCreateTensorDescriptor(&xd)); CD(cudnnCreateTensorDescriptor(&yd)); CD(cudnnCreateFilterDescriptor(&wd));
    CD(cudnnCreateConvolutionDescriptor(&cd));
    CD(cudnnSetTensor4dDescriptor(xd, fmt, dt, N, C, H, W)); CD(cudnnSetTensor4dDescriptor(yd, fmt, dt, N, K, H, W));
    CD(cudnnSetFilter4dDescriptor(wd, dt, fmt, K, C, R, S));
    CD(cudnnSetConvolution2dDescriptor(cd, 1, 1, 1, 1, 1, 1, CUDNN_CROSS_CORRELATION, CUDNN_DATA_FLOAT));
    CD(cudnnSetConvolutionMathType(cd, half ? CUDNN_TENSOR_OP_MATH : CUDNN_FMA_MATH));
    cudnnConvolutionFwdAlgoPerf_t perf[8]; int got = 0;
    CD(cudnnFindConvolutionForwardAlgorithm(h, xd, wd, cd, yd, 8, &got, perf));
    cudnnConvolutionFwdAlgo_t algo = perf[0].algo; size_t ws = perf[0].memory; void* wsp; CK(cudaMalloc(&wsp, std::max<size_t>(ws, 8)));
    float one = 1, zero = 0;
    auto f = [&] { CD(cudnnConvolutionForward(h, &one, xd, x, wd, w, cd, algo, wsp, ws, &zero, yd, y)); };
    int it = calibrate(f); std::vector<double> t;
    for (int r = 0; r < rounds; r++) t.push_back(time_dev(f, it));
    Stats s = stats(t);
    printf("%s %d %.4f %.4f %.2f %.1f\n", half ? "FP16_NHWC_tensorop" : "FP32_NCHW_fma", (int)algo, s.min * 1e3, s.med * 1e3,
           flops / s.min * 1e-12, ws / 1048576.0);
    cudaFree(x); cudaFree(w); cudaFree(y); cudaFree(wsp);
  }
  return 0;
}
