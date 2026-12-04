// cubql_bench.cu: cuBQL bounding-volume-hierarchy queries on the GB10, GPU against the Arm CPU.
// The same cuBQL query templates (cubql_common.h) run in a CUDA kernel here and in an OpenMP
// loop in cubql_cpu.cpp.
//   points N Q K R : N data points, Q query points (uniform in the unit cube), K nearest neighbours
//                    (K = 1 uses findClosest, K > 1 findKNN), R timed rounds
//   los    n NOBS R: the terrain of Chapter 16 (los.cpp: n x n cells, value noise, 30-unit masts)
//                    as 2(n-1)^2 triangles; one sight line per observer and target cell
// build: see build.sh
#include "cubql_common.h"
#include "cuBQL/builder/cuda.h"
#include <omp.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>

using namespace cuBQL;
using bench::mix64;
#define CK(x) do { cudaError_t e = (x); if (e != cudaSuccess) { \
  fprintf(stderr, "CUDA %s at %s:%d\n", cudaGetErrorString(e), __FILE__, __LINE__); exit(1); } } while (0)

static inline float urand(uint64_t i) { return (float)(mix64(i) >> 40) * (1.0f / 16777216.0f); }
template <class T> T *upload(const std::vector<T> &v) {
  T *d; CK(cudaMalloc(&d, v.size() * sizeof(T)));
  CK(cudaMemcpy(d, v.data(), v.size() * sizeof(T), cudaMemcpyHostToDevice)); return d; }

// ------------------------------------------------------------------ point queries
__global__ void kBoxes(box3f *b, const vec3f *p, int n) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) b[i] = box3f().including(p[i]);
}
template <int KMAX>
__global__ void kQuery(bvh3f bvh, const vec3f *data, const vec3f *qs, int nq, int K, float *out) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nq) return;
  knn::Candidate cand[KMAX];
  out[i] = bench::queryOne(bvh, data, qs[i], K, cand);
}

static void runPoints(int N, int Q, int K, int R) {
  std::vector<vec3f> data(N), qs(Q);
  for (int i = 0; i < N; i++) data[i] = vec3f(urand(3ull * i), urand(3ull * i + 1), urand(3ull * i + 2));
  for (int i = 0; i < Q; i++)
    qs[i] = vec3f(urand(1ull << 40 | 3ull * i), urand(1ull << 40 | (3ull * i + 1)), urand(1ull << 40 | (3ull * i + 2)));
  vec3f *dD = upload(data), *dQ = upload(qs);
  box3f *dB; CK(cudaMalloc(&dB, N * sizeof(box3f)));
  float *dOut; CK(cudaMalloc(&dOut, Q * sizeof(float)));
  std::vector<float> gOut(Q), cOut(Q);
  cudaEvent_t e0, e1, e2; cudaEventCreate(&e0); cudaEventCreate(&e1); cudaEventCreate(&e2);
  for (int r = -1; r < R; r++) {                         // r = -1: warm-up
    bvh3f bvh{};
    cudaEventRecord(e0);
    kBoxes<<<(N + 255) / 256, 256>>>(dB, dD, N);
    gpuBuilder(bvh, dB, N, BuildConfig());
    cudaEventRecord(e1);
    if (K == 1) kQuery<1><<<(Q + 127) / 128, 128>>>(bvh, dD, dQ, Q, K, dOut);
    else        kQuery<16><<<(Q + 127) / 128, 128>>>(bvh, dD, dQ, Q, K, dOut);
    cudaEventRecord(e2); CK(cudaEventSynchronize(e2)); CK(cudaGetLastError());
    float tb, tq; cudaEventElapsedTime(&tb, e0, e1); cudaEventElapsedTime(&tq, e1, e2);
    if (r >= 0) printf("{\"bench\":\"points\",\"dev\":\"gpu\",\"N\":%d,\"Q\":%d,\"K\":%d,\"round\":%d,"
                       "\"build_s\":%.6f,\"query_s\":%.6f}\n", N, Q, K, r, tb * 1e-3, tq * 1e-3);
    cuBQL::cuda::free(bvh);
  }
  CK(cudaMemcpy(gOut.data(), dOut, Q * sizeof(float), cudaMemcpyDeviceToHost));
  for (int r = 0; r < R; r++) {
    double tb, tq;
    cpu_points(data.data(), N, qs.data(), Q, K, cOut.data(), &tb, &tq);
    printf("{\"bench\":\"points\",\"dev\":\"cpu\",\"threads\":%d,\"N\":%d,\"Q\":%d,\"K\":%d,\"round\":%d,"
           "\"build_s\":%.6f,\"query_s\":%.6f}\n", omp_get_max_threads(), N, Q, K, r, tb, tq);
  }
  int mism = 0; double sum = 0;
  for (int i = 0; i < Q; i++) { if (gOut[i] != cOut[i]) mism++; sum += sqrt((double)gOut[i]); }
  printf("{\"bench\":\"points\",\"check\":1,\"N\":%d,\"Q\":%d,\"K\":%d,\"mismatch\":%d,\"mean_dist\":%.8g}\n",
         N, Q, K, mism, sum / Q);
  cudaFree(dD); cudaFree(dQ); cudaFree(dB); cudaFree(dOut);
}

// ------------------------------------------------------------------ line of sight, Chapter 16 terrain
static std::vector<float> makeTerrain(int n) {          // los.cpp, the same integer arithmetic
  const int G = 64; int gn = n / G + 2;
  std::vector<int> lat((size_t)gn * gn);
  for (size_t i = 0; i < lat.size(); i++) lat[i] = (int)(mix64(i + 77) % 1500);
  std::vector<float> H((size_t)n * n);
  for (int y = 0; y < n; y++) for (int x = 0; x < n; x++) {
    int cx = x / G, cy = y / G, fx = x % G, fy = y % G;
    int a = lat[(size_t)cy * gn + cx], b = lat[(size_t)cy * gn + cx + 1];
    int c = lat[(size_t)(cy + 1) * gn + cx], d = lat[(size_t)(cy + 1) * gn + cx + 1];
    int top = a * (G - fx) + b * fx, bot = c * (G - fx) + d * fx;
    int v = (top * (G - fy) + bot * fy) / (G * G);
    H[(size_t)y * n + x] = (float)(uint16_t)(100 + v + (int)(mix64((uint64_t)y * n + x) % 3));
  }
  return H;
}
__global__ void kTriBoxes(box3f *b, bench::Mesh m, int nt) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= nt) return;
  vec3i t = m.idx[i];
  b[i] = box3f().including(m.vtx[t.x]).including(m.vtx[t.y]).including(m.vtx[t.z]);
}
__global__ void kLos(bvh3f bvh, bench::Mesh m, int n, vec3f A, unsigned long long *cnt) {
  int x = blockIdx.x * blockDim.x + threadIdx.x, y = blockIdx.y * blockDim.y + threadIdx.y;
  bool v = false;
  if (x < n && y < n) v = bench::visible(bvh, m, A, vec3f((float)x, (float)y, m.vtx[(size_t)y * n + x].z));
  unsigned mask = __ballot_sync(0xffffffffu, v);         // one atomic per warp
  if (((threadIdx.y * blockDim.x + threadIdx.x) & 31) == 0 && mask)
    atomicAdd(cnt, (unsigned long long)__popc(mask));
}

static void runLos(int n, int K, int R) {
  std::vector<float> H = makeTerrain(n);
  std::vector<vec3f> vtx((size_t)n * n);
  for (int y = 0; y < n; y++) for (int x = 0; x < n; x++)
    vtx[(size_t)y * n + x] = vec3f((float)x, (float)y, H[(size_t)y * n + x]);
  std::vector<vec3i> idx; idx.reserve(2ull * (n - 1) * (n - 1));
  for (int y = 0; y + 1 < n; y++) for (int x = 0; x + 1 < n; x++) {
    int a = y * n + x, b = a + 1, c = a + n, d = c + 1;
    idx.push_back(vec3i(a, b, d)); idx.push_back(vec3i(a, d, c));
  }
  int nt = (int)idx.size();
  std::vector<vec3f> obs(K);
  for (int k = 0; k < K; k++) {                          // los.cpp: observers on a 30-unit mast
    int ox = (int)(mix64(1000 + k) % n), oy = (int)(mix64(2000 + k) % n);
    obs[k] = vec3f((float)ox, (float)oy, H[(size_t)oy * n + ox] + 30.f);
  }
  vec3f *dV = upload(vtx); vec3i *dI = upload(idx);
  bench::Mesh dm{dI, dV};
  box3f *dB; CK(cudaMalloc(&dB, (size_t)nt * sizeof(box3f)));
  unsigned long long *dC; CK(cudaMalloc(&dC, 8));
  cudaEvent_t e0, e1, e2; cudaEventCreate(&e0); cudaEventCreate(&e1); cudaEventCreate(&e2);
  unsigned long long gvis = 0;
  for (int r = -1; r < R; r++) {
    bvh3f bvh{};
    cudaEventRecord(e0);
    kTriBoxes<<<(nt + 255) / 256, 256>>>(dB, dm, nt);
    gpuBuilder(bvh, dB, nt, BuildConfig());
    cudaEventRecord(e1);
    CK(cudaMemsetAsync(dC, 0, 8));
    dim3 bs(16, 16), gr((n + 15) / 16, (n + 15) / 16);
    for (int k = 0; k < K; k++) kLos<<<gr, bs>>>(bvh, dm, n, obs[k], dC);
    cudaEventRecord(e2); CK(cudaEventSynchronize(e2)); CK(cudaGetLastError());
    CK(cudaMemcpy(&gvis, dC, 8, cudaMemcpyDeviceToHost));
    float tb, tq; cudaEventElapsedTime(&tb, e0, e1); cudaEventElapsedTime(&tq, e1, e2);
    if (r >= 0) printf("{\"bench\":\"los\",\"dev\":\"gpu\",\"n\":%d,\"tris\":%d,\"obs\":%d,\"round\":%d,"
                       "\"build_s\":%.6f,\"query_s\":%.6f,\"visible\":%llu}\n",
                       n, nt, K, r, tb * 1e-3, tq * 1e-3, gvis);
    cuBQL::cuda::free(bvh);
  }
  for (int r = 0; r < R; r++) {
    double tb, tq; unsigned long long cvis;
    cpu_los(vtx.data(), idx.data(), nt, n, obs.data(), K, &cvis, &tb, &tq);
    printf("{\"bench\":\"los\",\"dev\":\"cpu\",\"threads\":%d,\"n\":%d,\"tris\":%d,\"obs\":%d,\"round\":%d,"
           "\"build_s\":%.6f,\"query_s\":%.6f,\"visible\":%llu}\n", omp_get_max_threads(), n, nt, K, r, tb, tq, cvis);
  }
}

int main(int ac, char **av) {
  if (ac > 4 && !strcmp(av[1], "points"))
    runPoints(atoi(av[2]), atoi(av[3]), atoi(av[4]), ac > 5 ? atoi(av[5]) : 5);
  else if (ac > 3 && !strcmp(av[1], "los"))
    runLos(atoi(av[2]), atoi(av[3]), ac > 4 ? atoi(av[4]) : 5);
  else { fprintf(stderr, "usage: cubql_bench points N Q K [R] | los n NOBS [R]\n"); return 1; }
  return 0;
}
