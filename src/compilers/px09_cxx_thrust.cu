// px09_cxx_thrust.cu : Thrust from the CUDA toolkit (CCCL), compiled by nvcc.
//   nvcc -O3 -std=c++17 px09_cxx_thrust.cu -o thrust
#include "bench.h"
#include <thrust/copy.h>
#include <thrust/device_vector.h>
#include <thrust/execution_policy.h>
#include <thrust/functional.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/reduce.h>
#include <thrust/sort.h>
#include <thrust/transform.h>
#include <thrust/transform_reduce.h>
#include <thrust/version.h>

struct PiTerm {
  double h;
  __host__ __device__ double operator()(int64_t i) const {
    double x = ((double)i + 0.5) * h;
    return 4.0 / (1.0 + x * x);
  }
};
struct TriadOp {
  double s;
  __host__ __device__ double operator()(double b, double c) const { return b + s * c; }
};

static void sort_case(int lg) {
  uint32_t n = 1u << lg;
  std::vector<uint32_t> src(n), a(n);
  for (uint32_t i = 0; i < n; i++) src[i] = (uint32_t)mix64(i);
  thrust::device_vector<uint32_t> d(n);
  double ts = 1e300, tt = 1e300;
  for (int r = 0; r < 4; r++) {
    thrust::copy(src.begin(), src.end(), d.begin());
    dev_sync();
    double t0 = now();
    thrust::sort(d.begin(), d.end());  // radix sort for arithmetic keys
    dev_sync();
    double t1 = now();
    thrust::copy(d.begin(), d.end(), a.begin());
    double t2 = now();
    if (r > 0) { ts = std::min(ts, t1 - t0); tt = std::min(tt, t2 - t0); }
  }
  bool ok = std::is_sorted(a.begin(), a.end());
  uint64_t h = 0;
  for (uint32_t i = 0; i < n; i += 257) h += (uint64_t)a[i] * (i | 1);
  report("thrust_sort", "gpu", n, ts, n, "keys", ok ? (double)(h >> 16) : -1.0);
  report("thrust_sort_d2h", "gpu", n, tt, n, "keys", ok ? (double)(h >> 16) : -1.0);
  // sum of the keys on the device
  uint64_t sum = 0;
  double tr = best_of(5, [&] {
    sum = thrust::reduce(d.begin(), d.end(), (uint64_t)0, thrust::plus<uint64_t>());
  });
  report("thrust_reduce", "gpu", n, tr, n, "keys", (double)sum);
}

int main() {
  printf("Thrust %d.%d.%d\n", THRUST_MAJOR_VERSION, THRUST_MINOR_VERSION,
         THRUST_SUBMINOR_VERSION);
  sort_case(22);
  sort_case(26);
  // pi: transform_reduce over a counting iterator, no array of indices
  const int64_t n = int64_t(1) << 29;
  const double h = 1.0 / (double)n;
  double s = 0;
  thrust::counting_iterator<int64_t> first(0);
  s = thrust::transform_reduce(thrust::device, first, first + n, PiTerm{h}, 0.0,
                               thrust::plus<double>());
  double tp = best_of(3, [&] {
    s = thrust::transform_reduce(thrust::device, first, first + n, PiTerm{h}, 0.0,
                                 thrust::plus<double>());
  });
  report("thrust_pi", "gpu", (double)n, tp, (double)n, "points", s * h);
  // triad: thrust::transform over three device vectors
  const size_t m = size_t(1) << 25;
  thrust::device_vector<double> a(m), b(m, 1.0), c(m, 2.0);
  thrust::transform(b.begin(), b.end(), c.begin(), a.begin(), TriadOp{3.0});
  dev_sync();
  double tt = best_of(5, [&] {
    thrust::transform(b.begin(), b.end(), c.begin(), a.begin(), TriadOp{3.0});
    dev_sync();
  });
  double am = a[m / 2];
  report("thrust_triad", "gpu", m, tt, 24.0 * m, "bytes", am);
  return 0;
}
