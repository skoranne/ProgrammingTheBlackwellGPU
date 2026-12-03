// gold.cpp : correlation spectrum of a Gold family.  One source, two builds:
//   CPU : g++ -O3 -march=native -fopenmp -std=c++11 gold.cpp -o gold_cpu
//   GPU : nvcc -O3 -std=c++11 -arch=sm_121 -x cu gold.cpp -o gold_gpu
// Usage: gold_{cpu,gpu} [n=10] [repetitions=3] [launches=1]
// launches > 1 splits the GPU work into that many kernel launches (a GPU
// that also drives a display kills any kernel that runs for more than a few
// seconds).
#include <chrono>
#include <cstdio>
#include <cstring>
#include "gold.h"
#ifdef _OPENMP
#include <omp.h>
#endif

static double now() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}

#ifdef __CUDACC__
#include <cuda_runtime.h>
#define CK(x) do { cudaError_t e = (x); if (e != cudaSuccess) { \
  fprintf(stderr, "CUDA %s line %d\n", cudaGetErrorString(e), __LINE__); exit(2); } } while (0)

// one thread per ordered pair; the five counters are summed over the warp with
// shuffles and added to the global totals by one atomic per warp
__global__ void gold_k(GoldParams P, const uint64_t *D, unsigned long long *tot,
                       long first, long last) {
  long pair = first + (long)blockIdx.x * blockDim.x + threadIdx.x;
  unsigned cnt[5] = {0, 0, 0, 0, 0};
  if (pair < last) gold_pair(P, D, pair, cnt);
  for (int s = 0; s < 5; s++) {
    unsigned long long v = cnt[s];
    for (int off = 16; off > 0; off >>= 1) v += __shfl_down_sync(0xffffffffu, v, off);
    if ((threadIdx.x & 31) == 0 && v) atomicAdd(&tot[s], v);
  }
}
#endif

int main(int argc, char **argv) {
  int n = argc > 1 ? atoi(argv[1]) : 10;
  int reps = argc > 2 ? atoi(argv[2]) : 3;
  int launches = argc > 3 ? atoi(argv[3]) : 1;
  GoldParams P;
  double tg = now();
  std::vector<uint64_t> D = gold_family(n, P);
  tg = now() - tg;
  if (!P.n) { fprintf(stderr, "gold: degree %d not supported (5,6,7,9,10,11)\n", n); return 1; }
  long npairs = (long)P.K * P.K;
  GoldStats S;
  double best = 1e300;
#ifdef __CUDACC__
  const char *variant = "cuda";
  int threads = 0;
  uint64_t *dD;
  unsigned long long *dT;
  CK(cudaMalloc(&dD, D.size() * 8));
  CK(cudaMalloc(&dT, 5 * 8));
  CK(cudaMemcpy(dD, D.data(), D.size() * 8, cudaMemcpyHostToDevice));
  int bs = 128;
  long chunk = (npairs + launches - 1) / launches;
  for (int r = 0; r < reps; r++) {
    double t0 = now();
    CK(cudaMemset(dT, 0, 5 * 8));
    for (long first = 0; first < npairs; first += chunk) {
      long last = first + chunk < npairs ? first + chunk : npairs;
      gold_k<<<(unsigned)((last - first + bs - 1) / bs), bs>>>(P, dD, dT, first, last);
      CK(cudaGetLastError());
    }
    CK(cudaMemcpy(S.c, dT, 5 * 8, cudaMemcpyDeviceToHost));
    double t = now() - t0;
    if (t < best) best = t;
  }
#else
  const char *variant = "openmp";
  int threads = 1;
#ifdef _OPENMP
  threads = omp_get_max_threads();
#endif
  for (int r = 0; r < reps; r++) {
    double t0 = now();
    unsigned long long c0 = 0, c1 = 0, c2 = 0, c3 = 0, c4 = 0;
    const uint64_t *Dp = D.data();
#pragma omp parallel for schedule(dynamic, 64) reduction(+ : c0, c1, c2, c3, c4)
    for (long p = 0; p < npairs; p++) {
      unsigned cnt[5] = {0, 0, 0, 0, 0};
      gold_pair(P, Dp, p, cnt);
      c0 += cnt[0]; c1 += cnt[1]; c2 += cnt[2]; c3 += cnt[3]; c4 += cnt[4];
    }
    S.c[0] = c0; S.c[1] = c1; S.c[2] = c2; S.c[3] = c3; S.c[4] = c4;
    double t = now() - t0;
    if (t < best) best = t;
  }
#endif
  double corr = (double)npairs * P.N;
  int gps = gold_gps_check();
  bool ok = S.c[4] == 0 && S.c[3] == (unsigned long long)P.K &&
            S.c[0] + S.c[1] + S.c[2] + S.c[3] == (unsigned long long)corr;
  fprintf(stderr, "gold n=%d N=%d K=%d t=%d: C=-1 %llu, C=-t %llu, C=t-2 %llu, peaks %llu, other %llu -> %s; GPS C/A PRN1-10 %s\n",
          P.n, P.N, P.K, P.t, S.c[0], S.c[1], S.c[2], S.c[3], S.c[4],
          ok ? "three-valued" : "NOT three-valued", gps ? "MISMATCH" : "ok");
  printf("RESULT kernel=gold variant=%s lang=c++ threads=%d n=%d seconds=%.6f work=%.6e unit=correlations "
         "m1=%llu mt=%llu tm2=%llu peak=%llu other=%llu gen=%.6f\n",
         variant, threads, P.n, best, corr, S.c[0], S.c[1], S.c[2], S.c[3], S.c[4], tg);
  return ok && !gps ? 0 : 3;
}
