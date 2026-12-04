// batched_dx.cu: many small FP32 matrix products, with cuBLAS (strided batched) and with cuBLASDx
// (one thread block per problem, the product done in shared memory from inside our own kernel).
// Two workloads: a single product C = A B, and the chain E = relu(A B) C, which cuBLAS needs three
// launches for (GEMM, elementwise kernel, GEMM) and cuBLASDx does in one fused kernel.
// Build: nvcc -O3 -arch=sm_121 -std=c++17 --expt-relaxed-constexpr batched_dx.cu -I$SP/nvidia/mathdx/include
//        -I$SP/nvidia/mathdx/external/cutlass/include -lcublas -o batched_dx
#include "dense_common.h"
#include <cmath>
#include <functional>
#include <cublas_v2.h>
#include <cublasdx.hpp>

template <int N, int BD>
using GEMM = decltype(cublasdx::Size<N, N, N>() + cublasdx::Precision<float>() + cublasdx::Type<cublasdx::type::real>() +
                      cublasdx::Function<cublasdx::function::MM>() +
                      cublasdx::Arrangement<cublasdx::col_major, cublasdx::col_major, cublasdx::col_major>() +
                      cublasdx::SM<1210>() + cublasdx::Block() + cublasdx::BlockDim<BD>());

template <int N> __device__ void load(float* s, const float* g) {
  for (int i = threadIdx.x; i < N * N; i += blockDim.x) s[i] = g[i];
}
template <int N> __device__ void store(float* g, const float* s) {
  for (int i = threadIdx.x; i < N * N; i += blockDim.x) g[i] = s[i];
}
template <int N> __device__ void zero(float* s) {
  for (int i = threadIdx.x; i < N * N; i += blockDim.x) s[i] = 0.f;
}

// C = A B, one block per problem
template <int N, int BD> __global__ void __launch_bounds__(BD) dx_gemm(const float* A, const float* B, float* C) {
  extern __shared__ __align__(16) float sm[];
  float *sa = sm, *sb = sm + N * N, *sc = sm + 2 * N * N; size_t off = (size_t)blockIdx.x * N * N;
  load<N>(sa, A + off); load<N>(sb, B + off); zero<N>(sc); __syncthreads();
  GEMM<N, BD>().execute(1.f, sa, sb, 0.f, sc); __syncthreads();
  store<N>(C + off, sc);
}
// E = relu(A B) C in one kernel: the intermediate never leaves shared memory
template <int N, int BD> __global__ void __launch_bounds__(BD) dx_chain(const float* A, const float* B, const float* Cm, float* E) {
  extern __shared__ __align__(16) float sm[];
  float *sa = sm, *sb = sm + N * N, *sc = sm + 2 * N * N, *st = sm + 3 * N * N; size_t off = (size_t)blockIdx.x * N * N;
  load<N>(sa, A + off); load<N>(sb, B + off); load<N>(sc, Cm + off); zero<N>(st); __syncthreads();
  GEMM<N, BD>().execute(1.f, sa, sb, 0.f, st); __syncthreads();
  for (int i = threadIdx.x; i < N * N; i += blockDim.x) { st[i] = fmaxf(st[i], 0.f); sa[i] = 0.f; }
  __syncthreads();
  GEMM<N, BD>().execute(1.f, st, sc, 0.f, sa); __syncthreads();
  store<N>(E + off, sa);
}
__global__ void relu(float* x, size_t n) { size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; if (i < n) x[i] = fmaxf(x[i], 0.f); }
__global__ void d2f(const double* x, float* y, size_t n) { size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; if (i < n) y[i] = (float)x[i]; }

static cublasHandle_t bh;
static float maxrel(const float* a, const float* b, size_t n) {
  std::vector<float> x(n), y(n); CK(cudaMemcpy(x.data(), a, n * 4, cudaMemcpyDeviceToHost)); CK(cudaMemcpy(y.data(), b, n * 4, cudaMemcpyDeviceToHost));
  double e = 0, s = 0; for (size_t i = 0; i < n; i++) { e = std::max(e, (double)fabsf(x[i] - y[i])); s = std::max(s, (double)fabsf(y[i])); }
  return (float)(e / s);
}

template <int N, int BD> void run(int rounds) {
  const int batch = (16 << 20) / (N * N);   // 64 MB per operand
  size_t tot = (size_t)batch * N * N; unsigned g = (unsigned)((tot + 255) / 256);
  float *A, *B, *C, *E1, *E2, *T; double* tmp;
  CK(cudaMalloc(&A, tot * 4)); CK(cudaMalloc(&B, tot * 4)); CK(cudaMalloc(&C, tot * 4));
  CK(cudaMalloc(&E1, tot * 4)); CK(cudaMalloc(&E2, tot * 4)); CK(cudaMalloc(&T, tot * 4)); CK(cudaMalloc(&tmp, tot * 8));
  fill_dev(tmp, tot, 21); d2f<<<g, 256>>>(tmp, A, tot); fill_dev(tmp, tot, 22); d2f<<<g, 256>>>(tmp, B, tot);
  fill_dev(tmp, tot, 23); d2f<<<g, 256>>>(tmp, C, tot); CK(cudaFree(tmp));
  int sm1 = 3 * N * N * 4, sm2 = 4 * N * N * 4;
  CK(cudaFuncSetAttribute(dx_gemm<N, BD>, cudaFuncAttributeMaxDynamicSharedMemorySize, sm1));
  CK(cudaFuncSetAttribute(dx_chain<N, BD>, cudaFuncAttributeMaxDynamicSharedMemorySize, sm2));
  float one = 1, zero = 0; long long s = (long long)N * N;
  auto cub_gemm = [&] { CB(cublasSgemmStridedBatched(bh, CUBLAS_OP_N, CUBLAS_OP_N, N, N, N, &one, A, N, s, B, N, s, &zero, E1, N, s, batch)); };
  auto dx1 = [&] { dx_gemm<N, BD><<<batch, BD, sm1>>>(A, B, E2); };
  auto cub_chain = [&] {
    CB(cublasSgemmStridedBatched(bh, CUBLAS_OP_N, CUBLAS_OP_N, N, N, N, &one, A, N, s, B, N, s, &zero, T, N, s, batch));
    relu<<<g, 256>>>(T, tot);
    CB(cublasSgemmStridedBatched(bh, CUBLAS_OP_N, CUBLAS_OP_N, N, N, N, &one, T, N, s, C, N, s, &zero, E1, N, s, batch)); };
  auto dx2 = [&] { dx_chain<N, BD><<<batch, BD, sm2>>>(A, B, C, E2); };
  cub_gemm(); dx1(); CK(cudaDeviceSynchronize()); CK(cudaGetLastError()); float err1 = maxrel(E2, E1, tot);
  cub_chain(); dx2(); CK(cudaDeviceSynchronize()); CK(cudaGetLastError()); float err2 = maxrel(E2, E1, tot);
  const char* nm[] = {"cublas_strided_gemm", "cublasdx_gemm", "cublas_chain_3launch", "cublasdx_fused_chain"};
  std::function<void()> f[] = {cub_gemm, dx1, cub_chain, dx2};
  int it[4]; std::vector<double> t[4];
  for (int v = 0; v < 4; v++) it[v] = calibrate(f[v]);
  for (int r = 0; r < rounds; r++) for (int v = 0; v < 4; v++) t[v].push_back(time_dev(f[v], it[v]));
  for (int v = 0; v < 4; v++) { Stats st = stats(t[v]); double fl = (v < 2 ? 2.0 : 4.0) * N * N * (double)N * batch;
    printf("%d %d %s %.4f %.4f %.1f %.2e\n", N, batch, nm[v], st.min * 1e3, st.med * 1e3, fl / st.min * 1e-9, v == 1 ? err1 : v == 3 ? err2 : 0.f); }
  fflush(stdout);
  cudaFree(A); cudaFree(B); cudaFree(C); cudaFree(E1); cudaFree(E2); cudaFree(T);
}

int main(int argc, char** argv) {
  int rounds = argc > 1 ? atoi(argv[1]) : 5; CB(cublasCreate(&bh));
  printf("# FP32 batched small GEMM, cuBLASDx %d, rounds %d\n", CUBLASDX_VERSION, rounds);
  printf("N batch variant min_ms med_ms GFLOPS_best maxrel_vs_cublas\n");
  run<8, 32>(rounds); run<16, 64>(rounds); run<32, 128>(rounds); run<64, 256>(rounds);
  return 0;
}
