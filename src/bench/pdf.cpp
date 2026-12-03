// pdf : pair distribution function, the histogram of all interatomic
// distances of N atoms (Chapter 17).  N(N-1)/2 distances.
#include "bench.h"

static const int NB = 1024;  // histogram bins

HD static inline int pair_bin(const float *p, int i, int j, float scale) {
  float dx = p[3 * i] - p[3 * j], dy = p[3 * i + 1] - p[3 * j + 1],
        dz = p[3 * i + 2] - p[3 * j + 2];
  return (int)(sqrtf(dx * dx + dy * dy + dz * dz) * scale);
}

#ifdef __CUDACC__
// one thread per atom i, all j > i; a block keeps its histogram in shared
// memory and adds it to the global one at the end
__global__ void pdf_k(const float *p, int n, float scale, unsigned *hist) {
  __shared__ unsigned sh[NB];
  for (int b = threadIdx.x; b < NB; b += blockDim.x) sh[b] = 0;
  __syncthreads();
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < n)
    for (int j = i + 1; j < n; j++) atomicAdd(&sh[pair_bin(p, i, j, scale)], 1u);
  __syncthreads();
  for (int b = threadIdx.x; b < NB; b += blockDim.x)
    if (sh[b]) atomicAdd(&hist[b], sh[b]);
}
#endif

int main(int argc, char **argv) {
  int n = (int)arg_or(argc, argv, 1, 32768);
  const float box = 100.0f, scale = NB / (box * 1.7321f);
  std::vector<float> p(3 * (size_t)n);
  for (size_t i = 0; i < p.size(); i++) p[i] = box * unit_float(i + 5);
  std::vector<unsigned> hist(NB, 0);
  double t;
#ifdef __CUDACC__
  float *dp = dev_alloc<float>(3 * (size_t)n);
  unsigned *dh = dev_alloc<unsigned>(NB);
  to_dev(dp, p.data(), 3 * (size_t)n);
  int bs = 128;
  t = best_of(3, [&] {
    CK(cudaMemset(dh, 0, NB * sizeof(unsigned)));
    pdf_k<<<(n + bs - 1) / bs, bs>>>(dp, n, scale, dh);
    to_host(hist.data(), dh, NB);
  });
  const char *v = "gpu";
#else
  t = best_of(2, [&] {
    std::fill(hist.begin(), hist.end(), 0u);
#pragma omp parallel
    {
      std::vector<unsigned> loc(NB, 0);
#pragma omp for schedule(dynamic, 64) nowait
      for (int i = 0; i < n; i++)
        for (int j = i + 1; j < n; j++) loc[pair_bin(p.data(), i, j, scale)]++;
#pragma omp critical
      for (int b = 0; b < NB; b++) hist[b] += loc[b];
    }
  });
  const char *v = "cpu";
#endif
  double tot = 0, mom = 0;
  int peak = 0;
  for (int b = 0; b < NB; b++) {
    tot += hist[b];
    mom += (double)hist[b] * b;
    if (hist[b] > hist[peak]) peak = b;
  }
  fprintf(stderr, "pdf: %d atoms, %.0f pairs, peak at r=%.2f\n", n, tot,
          (peak + 0.5) / scale);
  report("pdf", v, n, t, tot, "pairs", mom / tot);
  return 0;
}
