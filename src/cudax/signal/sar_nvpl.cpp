// sar_nvpl.cpp : SAR range compression by the FFT route on the Arm cores with NVPL FFT
// (batched forward FFT, point-wise multiply with conj(H)/N, batched inverse FFT), same data
// generator as sar_fft.cu. Build: see build.sh.  Run: ./sar_nvpl <lines> <threads> [rounds]
#include <nvpl_fftw.h>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <algorithm>
#include <chrono>
static double now_ms() {
  return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count();
}
constexpr int N = 4096, M = 256;
int main(int argc, char **argv) {
  int lines = argc > 1 ? atoi(argv[1]) : 1024, nth = argc > 2 ? atoi(argv[2]) : 20;
  int rounds = argc > 3 ? atoi(argv[3]) : 7;
  size_t total = (size_t)lines * N;
  fftwf_complex *x = fftwf_alloc_complex(total), *w = fftwf_alloc_complex(total), *F = fftwf_alloc_complex(N);
  fftwf_init_threads(); fftwf_plan_with_nthreads(nth);
  int n[1] = {N};
  fftwf_plan pf = fftwf_plan_many_dft(1, n, lines, x, nullptr, 1, N, w, nullptr, 1, N, FFTW_FORWARD, FFTW_MEASURE);
  fftwf_plan pi = fftwf_plan_many_dft(1, n, lines, w, nullptr, 1, N, w, nullptr, 1, N, FFTW_BACKWARD, FFTW_MEASURE);
  fftwf_plan ph = fftwf_plan_dft_1d(N, F, F, FFTW_FORWARD, FFTW_ESTIMATE);
  std::vector<float> h(2 * M);
  for (int t = 0; t < M; t++) { double p = M_PI * 0.9 / M * (t - M / 2.0) * (t - M / 2.0); h[2*t] = cos(p); h[2*t+1] = sin(p); }
  for (int i = 0; i < N; i++) { F[i][0] = i < M ? h[2*i] : 0; F[i][1] = i < M ? h[2*i+1] : 0; }
  fftwf_execute(ph);
  for (int i = 0; i < N; i++) { F[i][0] /= N; F[i][1] = -F[i][1] / N; }
  unsigned long long s = 88172645463325252ULL;
  auto rnd = [&]() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return (double)(s >> 11) / 9007199254740992.0 - 0.5; };
  for (int l = 0; l < lines; l++) {
    fftwf_complex *xl = x + (size_t)l * N;
    for (int i = 0; i < N; i++) { xl[i][0] = 0.1 * rnd(); xl[i][1] = 0.1 * rnd(); }
    for (int k = 0; k < 3; k++) { int d = (k * 1237 + l * 31) % (N - M); double a = 1.0 + k;
      for (int t = 0; t < M; t++) { xl[d+t][0] += a * h[2*t]; xl[d+t][1] += a * h[2*t+1]; } }
  }
  auto run = [&]() {
    fftwf_execute(pf);
    #pragma omp parallel for num_threads(nth) schedule(static)
    for (long i = 0; i < (long)total; i++) {
      float a = w[i][0], b = w[i][1], c = F[i % N][0], d = F[i % N][1];
      w[i][0] = a * c - b * d; w[i][1] = a * d + b * c;
    }
    fftwf_execute(pi);
  };
  run();
  // check line 0 against the direct correlation (double)
  double num = 0, den = 0;
  for (int i = 0; i <= N - M; i++) {
    double re = 0, im = 0;
    for (int t = 0; t < M; t++) { double a = x[i+t][0], b = x[i+t][1], c = h[2*t], d = h[2*t+1]; re += a*c + b*d; im += b*c - a*d; }
    num += (w[i][0]-re)*(w[i][0]-re) + (w[i][1]-im)*(w[i][1]-im); den += re*re + im*im;
  }
  std::vector<double> ts;
  for (int r = 0; r < rounds; r++) { double a = now_ms(); run(); ts.push_back(now_ms() - a); }
  std::sort(ts.begin(), ts.end());
  printf("variant,lines,N,M,min_ms,med_ms,rel_err\n");
  printf("nvpl%d,%d,%d,%d,%.3f,%.3f,%.2e\n", nth, lines, N, M, ts[0], ts[ts.size()/2], sqrt(num/den));
  return 0;
}
