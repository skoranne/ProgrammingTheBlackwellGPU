// sar : range compression of synthetic aperture radar echoes (Chapter 19):
// every range line is correlated with the transmitted chirp (matched filter),
// here in the time domain: lines x samples x taps complex multiply-adds.
#include "bench.h"

// out = sum_t x[i+t] * conj(h[t]) ; interleaved (re, im)
HD static inline void mf_point(const float *x, const float *h, int taps,
                               float *out) {
  float re = 0, im = 0;
  for (int t = 0; t < taps; t++) {
    float xr = x[2 * t], xi = x[2 * t + 1], hr = h[2 * t], hi = h[2 * t + 1];
    re += xr * hr + xi * hi;
    im += xi * hr - xr * hi;
  }
  out[0] = re;
  out[1] = im;
}

#ifdef __CUDACC__
__global__ void sar_k(const float *x, const float *h, float *out, int lines,
                      int ns, int taps) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  int l = blockIdx.y;
  int no = ns - taps + 1;
  if (i < no)
    mf_point(x + 2 * ((size_t)l * ns + i), h, taps,
             out + 2 * ((size_t)l * no + i));
}
#endif

int main(int argc, char **argv) {
  int lines = (int)arg_or(argc, argv, 1, 1024);
  int ns = 4096, taps = 256, no = ns - taps + 1;
  std::vector<float> x(2 * (size_t)lines * ns), h(2 * taps),
      out(2 * (size_t)lines * no);
#pragma omp parallel for
  for (long i = 0; i < (long)x.size(); i++) x[i] = 2 * unit_float(i) - 1;
  for (int t = 0; t < taps; t++) {  // linear FM chirp
    double ph = M_PI * 0.5 * (double)(t - taps / 2) * (t - taps / 2) / taps;
    h[2 * t] = (float)cos(ph);
    h[2 * t + 1] = (float)sin(ph);
  }
  double t;
#ifdef __CUDACC__
  float *dx = dev_alloc<float>(x.size()), *dh = dev_alloc<float>(h.size()),
        *dout = dev_alloc<float>(out.size());
  to_dev(dx, x.data(), x.size());
  to_dev(dh, h.data(), h.size());
  int bs = 128;
  dim3 grid((no + bs - 1) / bs, lines);
  sar_k<<<grid, bs>>>(dx, dh, dout, lines, ns, taps);
  dev_sync();
  t = best_of(3, [&] {
    sar_k<<<grid, bs>>>(dx, dh, dout, lines, ns, taps);
    dev_sync();
  });
  to_host(out.data(), dout, out.size());
  const char *v = "gpu";
#else
  t = best_of(2, [&] {
#pragma omp parallel for schedule(static)
    for (int l = 0; l < lines; l++)
      for (int i = 0; i < no; i++)
        mf_point(&x[2 * ((size_t)l * ns + i)], h.data(), taps,
                 &out[2 * ((size_t)l * no + i)]);
  });
  const char *v = "cpu";
#endif
  double e = 0;
  for (size_t i = 0; i < out.size(); i += 37) e += (double)out[i] * out[i];
  report("sar", v, lines, t, (double)lines * no * taps, "cmacs", e);
  return 0;
}
