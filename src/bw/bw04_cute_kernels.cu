// bw04_cute_kernels.cu : two small experiments for the chapter "CuTe: Layouts
// as an Algebra", run on the GB10 (sm_121a).
//  (1) matmul: the 16x16 shared-memory kernel mm_tiled of src/bench/matmul.cpp,
//      and the same kernel written with CuTe tensors (local_tile /
//      local_partition).  Results must agree bit for bit; times are reported.
//  (2) transpose through a 32x32 shared-memory tile with three shared-memory
//      layouts: row-major (32,32):(32,1), padded (32,32):(33,1) and
//      Swizzle<5,0,5> o (32,32):(32,1).  Same arithmetic, different banks.
// Build: nvcc -O3 -std=c++17 -arch=sm_121a -I$CUTLASS/include bw04_cute_kernels.cu -o bw04_cute_kernels
// Usage: bw04_cute_kernels [n_matmul=1536] [n_transpose=8192] [reps=10]
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <vector>
#include <cuda_runtime.h>
#include <cute/tensor.hpp>
using namespace cute;

#define CK(x) do { cudaError_t e = (x); if (e != cudaSuccess) { \
  fprintf(stderr, "CUDA %s line %d\n", cudaGetErrorString(e), __LINE__); exit(2); } } while (0)

// ------------------------------------------------ (1) the book's kernel
#define TS 16
__global__ void mm_tiled(const float *A, const float *B, float *C, int n) {
  __shared__ float sa[TS][TS], sb[TS][TS];
  int tx = threadIdx.x, ty = threadIdx.y;
  int j = blockIdx.x * TS + tx, i = blockIdx.y * TS + ty;
  float s = 0;
  for (int t = 0; t < n / TS; t++) {
    sa[ty][tx] = A[(size_t)i * n + t * TS + tx];
    sb[ty][tx] = B[(size_t)(t * TS + ty) * n + j];
    __syncthreads();
    for (int k = 0; k < TS; k++) s += sa[ty][k] * sb[k][tx];
    __syncthreads();
  }
  C[(size_t)i * n + j] = s;
}

// ------------------------------------------------ (1) the same with CuTe
__global__ void mm_cute(const float *A, const float *B, float *C, int n) {
  // global tensors: row-major n x n, (M,K), (K,N), (M,N)
  Tensor mA = make_tensor(make_gmem_ptr(A), make_layout(make_shape(n, n), make_stride(n, Int<1>{})));
  Tensor mB = make_tensor(make_gmem_ptr(B), make_layout(make_shape(n, n), make_stride(n, Int<1>{})));
  Tensor mC = make_tensor(make_gmem_ptr(C), make_layout(make_shape(n, n), make_stride(n, Int<1>{})));
  auto bt = make_shape(Int<TS>{}, Int<TS>{});
  Tensor gA = local_tile(mA, bt, make_coord(blockIdx.y, _));            // (16,16,KT)
  Tensor gB = local_tile(mB, bt, make_coord(_, blockIdx.x));            // (16,16,KT)
  Tensor gC = local_tile(mC, bt, make_coord(blockIdx.y, blockIdx.x));   // (16,16)
  __shared__ float sa[TS * TS], sb[TS * TS];
  auto sL = make_layout(bt, make_stride(Int<TS>{}, Int<1>{}));          // = float sa[16][16]
  Tensor sA = make_tensor(make_smem_ptr(sa), sL);
  Tensor sB = make_tensor(make_smem_ptr(sb), sL);
  auto tL = make_layout(bt, make_stride(Int<TS>{}, Int<1>{}));          // (row,col) -> thread
  int tid = threadIdx.x + TS * threadIdx.y;
  Tensor tAgA = local_partition(gA, tL, tid);                           // (1,1,KT)
  Tensor tAsA = local_partition(sA, tL, tid);                           // (1,1)
  Tensor tBgB = local_partition(gB, tL, tid);
  Tensor tBsB = local_partition(sB, tL, tid);
  int ty = threadIdx.y, tx = threadIdx.x;
  float s = 0;
  for (int t = 0; t < size<2>(gA); ++t) {
    copy(tAgA(_, _, t), tAsA);
    copy(tBgB(_, _, t), tBsB);
    __syncthreads();
    for (int k = 0; k < TS; ++k) s += sA(ty, k) * sB(k, tx);
    __syncthreads();
  }
  gC(ty, tx) = s;
}

// ------------------------------------------------ (2) transpose
template <class SmemLayout>
__global__ void transpose_k(const float *in, float *out, int n, SmemLayout sl) {
  __shared__ float s[32 * 33];                       // room for the padded layout
  Tensor sT = make_tensor(make_smem_ptr(s), sl);     // (32,32): (row, col)
  int bx = blockIdx.x * 32, by = blockIdx.y * 32;
  int tx = threadIdx.x, ty = threadIdx.y;            // 32 x 8 threads
  for (int r = ty; r < 32; r += 8) sT(r, tx) = in[(size_t)(by + r) * n + bx + tx];
  __syncthreads();
  for (int r = ty; r < 32; r += 8) out[(size_t)(bx + r) * n + by + tx] = sT(tx, r);
}

static float elapsed_best(int reps, void (*f)(void *), void *arg) {
  cudaEvent_t a, b;
  CK(cudaEventCreate(&a));
  CK(cudaEventCreate(&b));
  float best = 1e30f;
  for (int r = 0; r < reps; ++r) {
    CK(cudaEventRecord(a));
    f(arg);
    CK(cudaGetLastError());
    CK(cudaEventRecord(b));
    CK(cudaEventSynchronize(b));
    float ms;
    CK(cudaEventElapsedTime(&ms, a, b));
    if (ms < best) best = ms;
  }
  CK(cudaEventDestroy(a));
  CK(cudaEventDestroy(b));
  return best;
}

struct MMArgs { const float *A, *B; float *C; int n; int which; };
static void run_mm(void *p) {
  MMArgs *m = (MMArgs *)p;
  dim3 bs(TS, TS), grid(m->n / TS, m->n / TS);
  if (m->which == 0) mm_tiled<<<grid, bs>>>(m->A, m->B, m->C, m->n);
  else mm_cute<<<grid, bs>>>(m->A, m->B, m->C, m->n);
}

struct TArgs { const float *in; float *out; int n; int which; };
static void run_t(void *p) {
  TArgs *t = (TArgs *)p;
  dim3 bs(32, 8), grid(t->n / 32, t->n / 32);
  auto rowm = make_layout(make_shape(Int<32>{}, Int<32>{}), make_stride(Int<32>{}, Int<1>{}));
  auto padd = make_layout(make_shape(Int<32>{}, Int<32>{}), make_stride(Int<33>{}, Int<1>{}));
  auto swz = composition(Swizzle<5, 0, 5>{}, rowm);
  if (t->which == 0) transpose_k<<<grid, bs>>>(t->in, t->out, t->n, rowm);
  if (t->which == 1) transpose_k<<<grid, bs>>>(t->in, t->out, t->n, padd);
  if (t->which == 2) transpose_k<<<grid, bs>>>(t->in, t->out, t->n, swz);
}

int main(int argc, char **argv) {
  int n = argc > 1 ? atoi(argv[1]) : 1536;
  int nt = argc > 2 ? atoi(argv[2]) : 8192;
  int reps = argc > 3 ? atoi(argv[3]) : 10;
  if (n % TS || nt % 32) { fprintf(stderr, "sizes must be multiples of 16 / 32\n"); return 1; }

  // ---- (1) matmul
  size_t nn = (size_t)n * n;
  std::vector<float> hA(nn), hB(nn), hC0(nn), hC1(nn);
  for (size_t i = 0; i < nn; ++i) {
    hA[i] = (float)((i * 2654435761u) % 1000) / 1000.0f - 0.5f;
    hB[i] = (float)((i * 40503u + 7) % 1000) / 1000.0f - 0.5f;
  }
  float *dA, *dB, *dC;
  CK(cudaMalloc(&dA, nn * 4));
  CK(cudaMalloc(&dB, nn * 4));
  CK(cudaMalloc(&dC, nn * 4));
  CK(cudaMemcpy(dA, hA.data(), nn * 4, cudaMemcpyHostToDevice));
  CK(cudaMemcpy(dB, hB.data(), nn * 4, cudaMemcpyHostToDevice));
  MMArgs m0{dA, dB, dC, n, 0}, m1{dA, dB, dC, n, 1};
  float t0 = elapsed_best(reps, run_mm, &m0);
  CK(cudaMemcpy(hC0.data(), dC, nn * 4, cudaMemcpyDeviceToHost));
  CK(cudaMemset(dC, 0, nn * 4));
  float t1 = elapsed_best(reps, run_mm, &m1);
  CK(cudaMemcpy(hC1.data(), dC, nn * 4, cudaMemcpyDeviceToHost));
  size_t diff = 0;
  for (size_t i = 0; i < nn; ++i) diff += memcmp(&hC0[i], &hC1[i], 4) != 0;
  // spot check against a CPU dot product
  double maxerr = 0;
  for (int s = 0; s < 64; ++s) {
    int i = (s * 97) % n, j = (s * 31 + 5) % n;
    double ref = 0;
    for (int k = 0; k < n; ++k) ref += (double)hA[(size_t)i * n + k] * hB[(size_t)k * n + j];
    double e = fabs(ref - hC1[(size_t)i * n + j]);
    if (e > maxerr) maxerr = e;
  }
  double fl = 2.0 * n * (double)n * n;
  printf("matmul n=%d  mm_tiled %.3f ms (%.2f TFLOP/s)  mm_cute %.3f ms (%.2f TFLOP/s)  "
         "differing elements %zu  max |err| vs CPU (64 samples) %.2e\n",
         n, t0, fl / t0 / 1e9, t1, fl / t1 / 1e9, diff, maxerr);
  CK(cudaFree(dA));
  CK(cudaFree(dB));
  CK(cudaFree(dC));

  // ---- (2) transpose
  size_t nt2 = (size_t)nt * nt;
  std::vector<float> hin(nt2), hout(nt2);
  for (size_t i = 0; i < nt2; ++i) hin[i] = (float)(i % 65521);
  float *din, *dout;
  CK(cudaMalloc(&din, nt2 * 4));
  CK(cudaMalloc(&dout, nt2 * 4));
  CK(cudaMemcpy(din, hin.data(), nt2 * 4, cudaMemcpyHostToDevice));
  const char *names[3] = {"row-major (32,32):(32,1)", "padded (32,32):(33,1)", "Swizzle<5,0,5> o (32,32):(32,1)"};
  for (int w = 0; w < 3; ++w) {
    CK(cudaMemset(dout, 0, nt2 * 4));
    TArgs ta{din, dout, nt, w};
    float tt = elapsed_best(reps, run_t, &ta);
    CK(cudaMemcpy(hout.data(), dout, nt2 * 4, cudaMemcpyDeviceToHost));
    size_t bad = 0;
    for (size_t r = 0; r < (size_t)nt; r += 7)
      for (size_t c = 0; c < (size_t)nt; c += 5) bad += hout[c * nt + r] != hin[r * nt + c];
    printf("transpose n=%d  %-34s %.3f ms  %.1f GB/s  wrong %zu\n", nt, names[w], tt,
           2.0 * nt2 * 4 / tt / 1e6, bad);
  }
  CK(cudaFree(din));
  CK(cudaFree(dout));
  return 0;
}
