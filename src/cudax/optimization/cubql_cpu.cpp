// cubql_cpu.cpp: the Arm-CPU baseline of cubql_bench: cuBQL's host builder (serial spatial median)
// and the same query templates as the GPU kernels, parallelised with OpenMP.
// g++ -O3 -std=c++17 -fopenmp -I$CUBQL -c cubql_cpu.cpp
#define CUBQL_CPU_BUILDER_IMPLEMENTATION 1
#include "cuBQL/builder/cpu.h"
#include "cubql_common.h"
#include <chrono>

using namespace cuBQL;
static double now() {
  return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

void cpu_points(const vec3f *data, int N, const vec3f *qs, int Q, int K, float *out,
                double *build_s, double *query_s) {
  std::vector<box3f> boxes(N);
  for (int i = 0; i < N; i++) boxes[i] = box3f().including(data[i]);
  bvh3f bvh{};
  double t0 = now();
  cpuBuilder(bvh, boxes.data(), N, BuildConfig());
  double t1 = now();
#pragma omp parallel for schedule(dynamic, 1024)
  for (int i = 0; i < Q; i++) {
    knn::Candidate cand[16];
    out[i] = bench::queryOne(bvh, data, qs[i], K, cand);
  }
  double t2 = now();
  cpu::freeBVH(bvh);
  *build_s = t1 - t0; *query_s = t2 - t1;
}

void cpu_los(const vec3f *vtx, const vec3i *idx, int nt, int n, const vec3f *obs, int K,
             unsigned long long *vis, double *build_s, double *query_s) {
  std::vector<box3f> boxes(nt);
  for (int i = 0; i < nt; i++)
    boxes[i] = box3f().including(vtx[idx[i].x]).including(vtx[idx[i].y]).including(vtx[idx[i].z]);
  bvh3f bvh{};
  double t0 = now();
  cpuBuilder(bvh, boxes.data(), nt, BuildConfig());
  double t1 = now();
  bench::Mesh m{idx, vtx};
  unsigned long long cnt = 0;
  for (int k = 0; k < K; k++) {
    vec3f A = obs[k];
#pragma omp parallel for schedule(dynamic, 8) reduction(+ : cnt)
    for (int y = 0; y < n; y++)
      for (int x = 0; x < n; x++)
        cnt += bench::visible(bvh, m, A, vec3f((float)x, (float)y, vtx[(size_t)y * n + x].z));
  }
  double t2 = now();
  cpu::freeBVH(bvh);
  *vis = cnt; *build_s = t1 - t0; *query_s = t2 - t1;
}
