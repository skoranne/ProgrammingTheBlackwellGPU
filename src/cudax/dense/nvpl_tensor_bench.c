/* nvpl_tensor_bench.c: the contraction of cutensor_bench.cu, C[m,u,n,v] = A[m,h,k,n] B[u,k,v,h], on the Arm CPU
 * with NVPL TENSOR (the CPU twin of the cuTENSOR 2 API) in FP32 and FP64.  Threads: argv[2] (default 20).
 * Build: gcc -O3 -fopenmp nvpl_tensor_bench.c -I$NVPL_ROOT/include -L$NVPL_ROOT/lib -l:libnvpl_tensor.so.0 -lm */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <omp.h>
#include <nvpl_tensor.h>
#define NT(x) do { nvpltensorStatus_t s_ = (x); if (s_ != NVPLTENSOR_STATUS_SUCCESS) { \
  fprintf(stderr, "nvpltensor %s at line %d\n", nvpltensorGetErrorString(s_), __LINE__); exit(1); } } while (0)
static double urand(unsigned long long i, unsigned long long seed) {
  unsigned long long z = i * 0x9E3779B97F4A7C15ull + seed * 0xD1B54A32D192ED03ull;
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ull; z = (z ^ (z >> 27)) * 0x94D049BB133111EBull; z ^= z >> 31;
  return (double)(z >> 11) * (2.0 / 9007199254740992.0) - 1.0;
}
static int cmp(const void* a, const void* b) { double x = *(double*)a, y = *(double*)b; return x < y ? -1 : x > y; }

int main(int argc, char** argv) {
  int rounds = argc > 1 ? atoi(argv[1]) : 5, thr = argc > 2 ? atoi(argv[2]) : 20;
  const int m = 96, n = 96, u = 96, v = 64, h = 64, k = 64;
  int32_t mA[] = {'m', 'h', 'k', 'n'}, mB[] = {'u', 'k', 'v', 'h'}, mC[] = {'m', 'u', 'n', 'v'};
  int64_t eA[] = {m, h, k, n}, eB[] = {u, k, v, h}, eC[] = {m, u, n, v};
  size_t nA = (size_t)m * h * k * n, nB = (size_t)u * k * v * h, nC = (size_t)m * u * n * v;
  double flops = 2.0 * m * n * u * v * h * k;
  nvpltensorHandle_t th; NT(nvpltensorCreate(&th)); NT(nvpltensorSetNumThreads(th, thr));
  printf("# NVPL TENSOR, %d threads, contraction %.3g flop, rounds %d\n", thr, flops, rounds);
  printf("variant min_ms med_ms GFLOPS_best relerr_vs_fp64\n");
  double *A64 = malloc(nA * 8), *B64 = malloc(nB * 8), *C64 = malloc(nC * 8);
  float *A32 = malloc(nA * 4), *B32 = malloc(nB * 4), *C32 = malloc(nC * 4);
  for (size_t i = 0; i < nA; i++) A32[i] = A64[i] = urand(i, 31);
  for (size_t i = 0; i < nB; i++) B32[i] = B64[i] = urand(i, 32);
  for (int p = 0; p < 2; p++) {          /* p = 0: FP64, p = 1: FP32 */
    nvpltensorDataType_t dt = p ? NVPLTENSOR_R_32F : NVPLTENSOR_R_64F;
    nvpltensorComputeDescriptor_t cd = p ? NVPLTENSOR_COMPUTE_DESC_32F : NVPLTENSOR_COMPUTE_DESC_64F;
    nvpltensorTensorDescriptor_t dA, dB, dC;
    NT(nvpltensorCreateTensorDescriptor(th, &dA, 4, eA, NULL, dt, 64));
    NT(nvpltensorCreateTensorDescriptor(th, &dB, 4, eB, NULL, dt, 64));
    NT(nvpltensorCreateTensorDescriptor(th, &dC, 4, eC, NULL, dt, 64));
    nvpltensorOperationDescriptor_t op;
    NT(nvpltensorCreateContraction(th, &op, dA, mA, NVPLTENSOR_OP_IDENTITY, dB, mB, NVPLTENSOR_OP_IDENTITY,
                                   dC, mC, NVPLTENSOR_OP_IDENTITY, dC, mC, cd));
    nvpltensorPlanPreference_t pref; NT(nvpltensorCreatePlanPreference(th, &pref, NVPLTENSOR_ALGO_DEFAULT, NVPLTENSOR_JIT_MODE_NONE));
    uint64_t ws; NT(nvpltensorEstimateWorkspaceSize(th, op, pref, NVPLTENSOR_WORKSPACE_DEFAULT, &ws));
    nvpltensorPlan_t plan; NT(nvpltensorCreatePlan(th, &plan, op, pref, ws)); void* W = malloc(ws ? ws : 8);
    double a64 = 1, b64 = 0; float a32 = 1, b32 = 0; double t[16];
    const void *al = p ? (void*)&a32 : (void*)&a64, *be = p ? (void*)&b32 : (void*)&b64;
    void *A = p ? (void*)A32 : (void*)A64, *B = p ? (void*)B32 : (void*)B64, *C = p ? (void*)C32 : (void*)C64;
    NT(nvpltensorContract(th, plan, al, A, B, be, C, C, W, ws));     /* warm-up */
    for (int r = 0; r < rounds; r++) {
      double w0 = omp_get_wtime(); NT(nvpltensorContract(th, plan, al, A, B, be, C, C, W, ws)); t[r] = omp_get_wtime() - w0;
    }
    qsort(t, rounds, sizeof(double), cmp);
    double e = 0, q = 0;
    if (p) for (size_t i = 0; i < nC; i++) { e += (C32[i] - C64[i]) * (C32[i] - C64[i]); q += C64[i] * C64[i]; }
    printf("%s %.2f %.2f %.1f %.2e\n", p ? "FP32" : "FP64", t[0] * 1e3, t[rounds / 2] * 1e3, flops / t[0] * 1e-9, p ? sqrt(e / q) : 0.0);
    free(W);
  }
  return 0;
}
