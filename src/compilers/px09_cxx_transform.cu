// px09_cxx_transform.cu : a kernel template as a kernel generator.
//   nvcc -O3 -std=c++17 --extended-lambda px09_cxx_transform.cu -o transform
//   nvcc -O3 -std=c++17 --extended-lambda -ptx px09_cxx_transform.cu -o px09_cxx_transform.ptx
#include "bench.h"

// hand-written reference: the triad kernel of the suite
__global__ void triad_k(double *a, const double *b, const double *c, double s,
                        size_t n) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) a[i] = b[i] + s * c[i];
}

// the generator: out[i] = f(x[i], y[i]) for any element type and any callable
template <class T, class F>
__global__ void transform_k(T *out, const T *x, const T *y, size_t n, F f) {
  size_t i = (size_t)blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n) out[i] = f(x[i], y[i]);
}

// host side: deduce the types, compute the grid, launch
template <class T, class F>
void transform(T *out, const T *x, const T *y, size_t n, F f) {
  const int bs = 256;
  transform_k<<<(unsigned)((n + bs - 1) / bs), bs>>>(out, x, y, n, f);
}

struct Triad {  // function object with state
  double s;
  __device__ double operator()(double b, double c) const { return b + s * c; }
};
struct Saxpy {
  float a;
  __device__ float operator()(float x, float y) const { return a * x + y; }
};
struct MaxU {  // stateless
  __device__ uint32_t operator()(uint32_t x, uint32_t y) const { return x > y ? x : y; }
};

int main(int argc, char **argv) {
  size_t n = (size_t)arg_or(argc, argv, 1, 1L << 25);
  const double s = 3.0;
  std::vector<double> a(n), b(n), c(n);
#pragma omp parallel for
  for (long i = 0; i < (long)n; i++) {
    b[i] = (double)(i & 1023);
    c[i] = (double)((i >> 3) & 255);
  }
  double *da = dev_alloc<double>(n), *db = dev_alloc<double>(n),
         *dc = dev_alloc<double>(n);
  to_dev(db, b.data(), n);
  to_dev(dc, c.data(), n);
  const int bs = 256;
  unsigned grid = (unsigned)((n + bs - 1) / bs);
  auto check = [&] {
    to_host(a.data(), da, n);
    double chk = 0;
    for (size_t i = 0; i < n; i += 4097) chk += a[i];
    return chk;
  };
  for (int round = 0; round < 3; round++) {
    triad_k<<<grid, bs>>>(da, db, dc, s, n);
    dev_sync();
    double t0 = best_of(5, [&] { triad_k<<<grid, bs>>>(da, db, dc, s, n); dev_sync(); });
    report("triad_hand", "gpu", n, t0, 24.0 * n, "bytes", check());

    transform(da, db, dc, n, Triad{s});
    dev_sync();
    double t1 = best_of(5, [&] { transform(da, db, dc, n, Triad{s}); dev_sync(); });
    report("triad_functor", "gpu", n, t1, 24.0 * n, "bytes", check());

    auto lam = [s] __device__(double x, double y) { return x + s * y; };
    transform(da, db, dc, n, lam);
    dev_sync();
    double t2 = best_of(5, [&] { transform(da, db, dc, n, lam); dev_sync(); });
    report("triad_lambda", "gpu", n, t2, 24.0 * n, "bytes", check());
  }
  // two more instantiations of the same template (float and uint32_t)
  size_t m = n;
  float *fx = dev_alloc<float>(m), *fy = dev_alloc<float>(m), *fo = dev_alloc<float>(m);
  CK(cudaMemset(fx, 0, 4 * m)); CK(cudaMemset(fy, 0, 4 * m));
  transform(fo, fx, fy, m, Saxpy{2.0f});
  dev_sync();
  double t3 = best_of(5, [&] { transform(fo, fx, fy, m, Saxpy{2.0f}); dev_sync(); });
  report("saxpy_functor", "gpu", m, t3, 12.0 * m, "bytes", 0);
  uint32_t *ux = (uint32_t *)fx, *uy = (uint32_t *)fy, *uo = (uint32_t *)fo;
  transform(uo, ux, uy, m, MaxU{});
  dev_sync();
  double t4 = best_of(5, [&] { transform(uo, ux, uy, m, MaxU{}); dev_sync(); });
  report("maxu_functor", "gpu", m, t4, 12.0 * m, "bytes", 0);
  return 0;
}
