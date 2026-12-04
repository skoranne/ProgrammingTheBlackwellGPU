// cubql_common.h: query code shared by the GPU (cubql_bench.cu, nvcc) and CPU (cubql_cpu.cpp, g++)
// halves of the cuBQL benchmark. The CPU half must be compiled by the host compiler: under nvcc,
// cuBQL's findClosest() resolves to a device-only overload, and the host copy of it calls exit(1).
#pragma once
#include "cuBQL/bvh.h"
#include "cuBQL/queries/pointData/findClosest.h"
#include "cuBQL/queries/pointData/knn.h"
#include "cuBQL/queries/triangleData/Triangle.h"
#include "cuBQL/traversal/rayQueries.h"
#include "cuBQL/queries/triangleData/math/rayTriangleIntersections.h"
#include <cstdint>
#include <vector>

namespace bench {
using namespace cuBQL;

inline uint64_t mix64(uint64_t x) {                     // the suite's mixer (bench.h)
  x += 0x9e3779b97f4a7c15ull;
  x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ull;
  x = (x ^ (x >> 27)) * 0x94d049bb133111ebull;
  return x ^ (x >> 31);
}

// squared distance to the nearest (K = 1) or the K-th nearest (K > 1) data point
inline __cubql_both float queryOne(bvh3f bvh, const vec3f *data, vec3f q, int K, knn::Candidate *cand) {
  if (K == 1) {
    int id = points::findClosest(bvh, data, q);
    vec3f d = data[id] - q;
    return dot(d, d);
  }
  knn::Result r = points::findKNN(cand, K, bvh, data, q);
  return r.sqrDistMax;
}

struct Mesh { const vec3i *idx; const vec3f *vtx; };

// sight line from observer A to target B on a triangle mesh, stopped just short of B so that
// the triangles around the target itself do not count as occluders
inline __cubql_both bool visible(bvh3f bvh, Mesh m, vec3f A, vec3f B) {
  bool vis = true;
  Ray ray(A, B - A, 0.f, 0.9999f);
  auto perTri = [&](uint32_t id) -> int {
    vec3i t = m.idx[id];
    if (rayIntersectsTriangle(ray, Triangle{m.vtx[t.x], m.vtx[t.y], m.vtx[t.z]})) {
      vis = false;
      return CUBQL_TERMINATE_TRAVERSAL;
    }
    return CUBQL_CONTINUE_TRAVERSAL;
  };
  fixedRayQuery::forEachPrim(perTri, bvh, ray);
  return vis;
}
} // namespace bench

// CPU half (cubql_cpu.cpp): cuBQL host builder + OpenMP query loops; times in seconds
void cpu_points(const cuBQL::vec3f *data, int N, const cuBQL::vec3f *qs, int Q, int K, float *out,
                double *build_s, double *query_s);
void cpu_los(const cuBQL::vec3f *vtx, const cuBQL::vec3i *idx, int nt, int n, const cuBQL::vec3f *obs,
             int K, unsigned long long *vis, double *build_s, double *query_s);
