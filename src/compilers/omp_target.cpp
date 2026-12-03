// omp_target.cpp : three kernels with OpenMP only.
// GPU  : nvc++ -O3 -mp=gpu  -Minfo=mp omp_target.cpp
// CPU  : nvc++ -O3 -mp=multicore omp_target.cpp   (or g++ -O3 -fopenmp: the
//        target regions then run on the host)
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <vector>

static double now() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}

int main() {
  // --- pi : 2^29 points, reduction on the device -------------------------
  const long n = 1L << 29;
  const double h = 1.0 / (double)n;
  double best = 1e300, s = 0;
  for (int rep = 0; rep < 3; rep++) {
    double t = now();
    s = 0;
#pragma omp target teams distribute parallel for reduction(+ : s)
    for (long i = 0; i < n; i++) {
      double x = ((double)i + 0.5) * h;
      s += 4.0 / (1.0 + x * x);
    }
    t = now() - t;
    if (t < best) best = t;
  }
  printf("RESULT kernel=omp_pi seconds=%.6f check=%.15e\n", best, s * h);

  // --- triad : 2^25 doubles, data kept on the device across repetitions --
  const long m = 1L << 25;
  double *a = (double *)malloc(m * sizeof(double));
  double *b = (double *)malloc(m * sizeof(double));
  double *c = (double *)malloc(m * sizeof(double));
  for (long i = 0; i < m; i++) {
    b[i] = (double)(i & 1023);
    c[i] = (double)((i >> 3) & 255);
  }
  best = 1e300;
  double tmap = now();
#pragma omp target data map(to : b[0 : m], c[0 : m]) map(from : a[0 : m])
  {
    tmap = now() - tmap;
    for (int rep = 0; rep < 5; rep++) {
      double t = now();
#pragma omp target teams distribute parallel for
      for (long i = 0; i < m; i++) a[i] = b[i] + 3.0 * c[i];
      t = now() - t;
      if (t < best) best = t;
    }
  }
  double chk = 0;
  for (long i = 0; i < m; i += 4097) chk += a[i];
  printf("RESULT kernel=omp_triad seconds=%.6f check=%.15e\n", best, chk);
  printf("RESULT kernel=omp_triad_map_enter seconds=%.6f check=0\n", tmap);

  // --- matmul : 1536^2 single precision, one device thread per (i,j) -----
  const int N = 1536;
  std::vector<float> A((size_t)N * N), B((size_t)N * N), C((size_t)N * N);
  for (size_t i = 0; i < A.size(); i++) {
    A[i] = (float)((i * 2654435761u) % 1000) * 1e-3f - 0.5f;
    B[i] = (float)((i * 40503u) % 1000) * 1e-3f - 0.5f;
  }
  float *pa = A.data(), *pb = B.data(), *pc = C.data();
  best = 1e300;
#pragma omp target data map(to : pa[0 : N * N], pb[0 : N * N]) map(from : pc[0 : N * N])
  for (int rep = 0; rep < 3; rep++) {
    double t = now();
#pragma omp target teams distribute parallel for collapse(2)
    for (int i = 0; i < N; i++)
      for (int j = 0; j < N; j++) {
        float acc = 0;
        for (int k = 0; k < N; k++) acc += pa[i * N + k] * pb[k * N + j];
        pc[i * N + j] = acc;
      }
    t = now() - t;
    if (t < best) best = t;
  }
  double e = 0;
  for (size_t i = 0; i < C.size(); i += 61) e += (double)C[i] * C[i];
  printf("RESULT kernel=omp_matmul seconds=%.6f check=%.9e\n", best, e);
  free(a); free(b); free(c);
  return 0;
}
