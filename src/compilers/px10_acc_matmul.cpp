// px10_acc_matmul.cpp : the naive matrix product of acc_kernels.cpp with five
// OpenACC loop mappings (Chapter "OpenMP and OpenACC").
// nvc++ -O3 -acc=gpu -Minfo=accel px10_acc_matmul.cpp -o px10_acc_matmul
#include <chrono>
#include <cstdio>
#include <vector>

static double now() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}
static const int N = 1536;

// v0: as in acc_kernels.cpp; the compiler decides what to do with the k loop
static void mm_auto(const float *pa, const float *pb, float *pc) {
#pragma acc parallel loop collapse(2) present(pa[0 : N * N], pb[0 : N * N], pc[0 : N * N])
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++) {
      float acc = 0;
      for (int k = 0; k < N; k++) acc += pa[i * N + k] * pb[k * N + j];
      pc[i * N + j] = acc;
    }
}

// v1: the k loop is declared sequential
static void mm_seq(const float *pa, const float *pb, float *pc) {
#pragma acc parallel loop collapse(2) present(pa[0 : N * N], pb[0 : N * N], pc[0 : N * N])
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++) {
      float acc = 0;
#pragma acc loop seq
      for (int k = 0; k < N; k++) acc += pa[i * N + k] * pb[k * N + j];
      pc[i * N + j] = acc;
    }
}

// v2: the mapping written out: gangs and vector lanes over (i,j), k sequential
static void mm_gv(const float *pa, const float *pb, float *pc) {
#pragma acc parallel loop gang vector collapse(2) present(pa[0 : N * N], pb[0 : N * N], pc[0 : N * N])
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++) {
      float acc = 0;
#pragma acc loop seq
      for (int k = 0; k < N; k++) acc += pa[i * N + k] * pb[k * N + j];
      pc[i * N + j] = acc;
    }
}

// v3: as v2 with blocks of 256 threads, the block size of the CUDA program
static void mm_gv256(const float *pa, const float *pb, float *pc) {
#pragma acc parallel loop gang vector collapse(2) vector_length(256) present(pa[0 : N * N], pb[0 : N * N], pc[0 : N * N])
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++) {
      float acc = 0;
#pragma acc loop seq
      for (int k = 0; k < N; k++) acc += pa[i * N + k] * pb[k * N + j];
      pc[i * N + j] = acc;
    }
}

// v4: gang on i, vector on j, k sequential (no collapse)
static void mm_gang_vec(const float *pa, const float *pb, float *pc) {
#pragma acc parallel loop gang present(pa[0 : N * N], pb[0 : N * N], pc[0 : N * N])
  for (int i = 0; i < N; i++) {
#pragma acc loop vector
    for (int j = 0; j < N; j++) {
      float acc = 0;
#pragma acc loop seq
      for (int k = 0; k < N; k++) acc += pa[i * N + k] * pb[k * N + j];
      pc[i * N + j] = acc;
    }
  }
}

// v5: the kernels construct: the compiler must prove independence itself
static void mm_kernels(const float *restrict pa, const float *restrict pb, float *restrict pc) {
#pragma acc kernels present(pa[0 : N * N], pb[0 : N * N], pc[0 : N * N])
  for (int i = 0; i < N; i++)
    for (int j = 0; j < N; j++) {
      float acc = 0;
      for (int k = 0; k < N; k++) acc += pa[i * N + k] * pb[k * N + j];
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
  struct { const char *name; fn f; } v[] = {
      {"auto", mm_auto},       {"k_seq", mm_seq},          {"gang_vector", mm_gv},
      {"gang_vector_256", mm_gv256}, {"gang_i_vector_j", mm_gang_vec}, {"kernels", mm_kernels}};
#pragma acc data copyin(pa[0 : N * N], pb[0 : N * N]) create(pc[0 : N * N])
  for (auto &x : v) {
    double best = 1e300;
    for (int rep = 0; rep < 7; rep++) {
      double t = now();
      x.f(pa, pb, pc);
      t = now() - t;
      if (t < best) best = t;
    }
#pragma acc update self(pc[0 : N * N])
    double e = 0;
    for (size_t i = 0; i < C.size(); i += 61) e += (double)C[i] * C[i];
    printf("RESULT kernel=acc_matmul_%s seconds=%.6f check=%.9e\n", x.name, best, e);
  }
  return 0;
}
