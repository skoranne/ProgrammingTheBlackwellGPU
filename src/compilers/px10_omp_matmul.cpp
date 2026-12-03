// px10_omp_matmul.cpp : the naive matrix product of omp_target.cpp with 32-bit
// and 64-bit subscripts (Chapter "OpenMP and OpenACC").
// nvc++ -O3 -mp=gpu -Minfo=mp px10_omp_matmul.cpp -o px10_omp_matmul
#include <cstdio>
#include <omp.h>
#include <vector>

static const int N = 1536;

// v0: as in omp_target.cpp: int subscripts i * N + k
static void mm_int(const float *pa, const float *pb, float *pc) {
#pragma omp target teams distribute parallel for collapse(2)
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++) {
      float acc = 0;
      for (int k = 0; k < N; k++) acc += pa[i * N + k] * pb[k * N + j];
      pc[i * N + j] = acc;
    }
}

// v1: 64-bit subscripts, as in the CUDA kernel mm_naive of the suite
static void mm_long(const float *pa, const float *pb, float *pc) {
#pragma omp target teams distribute parallel for collapse(2)
  for (long i = 0; i < N; i++)
    for (long j = 0; j < N; j++) {
      float acc = 0;
      for (long k = 0; k < N; k++) acc += pa[i * N + k] * pb[k * N + j];
      pc[i * N + j] = acc;
    }
}

// v2: 64-bit subscripts and the inner loop marked simd
static void mm_long_simd(const float *pa, const float *pb, float *pc) {
#pragma omp target teams distribute parallel for collapse(2)
  for (long i = 0; i < N; i++)
    for (long j = 0; j < N; j++) {
      float acc = 0;
#pragma omp simd reduction(+ : acc)
      for (long k = 0; k < N; k++) acc += pa[i * N + k] * pb[k * N + j];
      pc[i * N + j] = acc;
    }
}

int main() {
  std::vector<float> A((size_t)N * N), B((size_t)N * N), C((size_t)N * N);
  for (size_t i = 0; i < A.size(); i++) {
    A[i] = (float)((i * 2654435761u) % 1000) * 1e-3f - 0.5f;
    B[i] = (float)((i * 40503u) % 1000) * 1e-3f - 0.5f;
  }
  float *pa = A.data(), *pb = B.data(), *pc = C.data();
  typedef void (*fn)(const float *, const float *, float *);
  struct { const char *name; fn f; } v[] = {{"int", mm_int}, {"long", mm_long}, {"long_simd", mm_long_simd}};
#pragma omp target data map(to : pa[0 : N * N], pb[0 : N * N]) map(alloc : pc[0 : N * N])
  for (auto &x : v) {
    double best = 1e300;
    for (int rep = 0; rep < 7; rep++) {
      double t = omp_get_wtime();
      x.f(pa, pb, pc);
      t = omp_get_wtime() - t;
      if (t < best) best = t;
    }
#pragma omp target update from(pc[0 : N * N])
    double e = 0;
    for (size_t i = 0; i < C.size(); i += 61) e += (double)C[i] * C[i];
    printf("RESULT kernel=omp_matmul_%s seconds=%.6f check=%.9e\n", x.name, best, e);
  }
  return 0;
}
