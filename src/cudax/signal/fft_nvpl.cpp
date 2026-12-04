// fft_nvpl.cpp : NVPL FFT (FFTW3 interface) on the Arm cores of the GB10, for the
// same cases as fft_bench.cu.
// Build: g++ -O3 -std=c++17 -fopenmp -I$NVPL_ROOT/include fft_nvpl.cpp \
//          -L$NVPL_ROOT/lib -l:libnvpl_fftw.so.0 -Wl,-rpath,$NVPL_ROOT/lib -o fft_nvpl
// Run:   OMP_PROC_BIND=spread ./fft_nvpl all 20
#include <nvpl_fftw.h>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <algorithm>
#include <chrono>
#include "fft_common.h"

static double now_ms() {
  return std::chrono::duration<double, std::milli>(
    std::chrono::steady_clock::now().time_since_epoch()).count();
}

int main(int argc, char **argv) {
  std::string set = argc > 1 ? argv[1] : "all";
  int nth = argc > 2 ? atoi(argv[2]) : 20;
  int rounds = argc > 3 ? atoi(argv[3]) : 5;
  unsigned flags = (argc > 4 && std::string(argv[4]) == "estimate") ? FFTW_ESTIMATE : FFTW_MEASURE;
  fftwf_init_threads(); fftw_init_threads();
  fftwf_plan_with_nthreads(nth); fftw_plan_with_nthreads(nth);
  printf("# NVPL FFT, threads %d, rounds %d, %s\n", nth, rounds, flags == FFTW_ESTIMATE ? "ESTIMATE" : "MEASURE");
  printf("lib,kind,shape,batch,plan_ms,ws_MB,min_ms,med_ms,gflops,GBps\n");
  for (const FftCase &c : fft_cases(set)) {
    long pts = case_points(c) * c.batch;
    size_t ein = c.kind == "z2z" ? 16 : (c.kind == "r2c" ? 4 : 8);
    size_t eout = c.kind == "z2z" ? 16 : 8;
    long opts = c.kind == "r2c" ? (c.n[0] / 2 + 1) * c.batch : pts;
    float *in = (float *)fftwf_malloc(pts * ein), *out = (float *)fftwf_malloc(opts * eout);
    int n[3] = {(int)c.n[0], (int)c.n[1], (int)c.n[2]};
    double t0 = now_ms();
    fftwf_plan pf = nullptr; fftw_plan pd = nullptr;
    long idist = case_points(c), odist = c.kind == "r2c" ? c.n[0] / 2 + 1 : idist;
    if (c.kind == "c2c")
      pf = fftwf_plan_many_dft(c.rank, n, (int)c.batch, (fftwf_complex *)in, nullptr, 1, idist,
                               (fftwf_complex *)out, nullptr, 1, odist, FFTW_FORWARD, flags);
    else if (c.kind == "r2c")
      pf = fftwf_plan_many_dft_r2c(c.rank, n, (int)c.batch, in, nullptr, 1, idist,
                                   (fftwf_complex *)out, nullptr, 1, odist, flags);
    else
      pd = fftw_plan_many_dft(c.rank, n, (int)c.batch, (fftw_complex *)in, nullptr, 1, idist,
                              (fftw_complex *)out, nullptr, 1, odist, FFTW_FORWARD, flags);
    double plan_ms = now_ms() - t0;
    if (!pf && !pd) { printf("nvpl,%s,%s,%ld,plan failed\n", c.kind.c_str(), case_name(c).c_str(), c.batch); continue; }
    // initialise after planning (MEASURE overwrites the arrays); first touch by all threads
    #pragma omp parallel for num_threads(nth) schedule(static)
    for (long i = 0; i < (long)(pts * ein / 4); i++)
      in[i] = sinf(0.001f * (float)(i % 100003)) + 0.25f * cosf(0.37f * (float)(i % 977));
    #pragma omp parallel for num_threads(nth) schedule(static)
    for (long i = 0; i < (long)(opts * eout / 4); i++) out[i] = 0.f;
    auto exec = [&]() { if (pf) fftwf_execute(pf); else fftw_execute(pd); };
    exec();
    double a = now_ms(); exec(); double one = now_ms() - a;
    int reps = std::max(1, std::min(200, (int)(100.0 / std::max(one, 1e-3))));   // ~100 ms per round
    std::vector<double> ts;
    for (int r = 0; r < rounds; r++) {
      a = now_ms();
      for (int i = 0; i < reps; i++) exec();
      ts.push_back((now_ms() - a) / reps);
    }
    std::sort(ts.begin(), ts.end());
    double mn = ts[0], md = ts[ts.size() / 2];
    double bytes = (double)pts * ein + (double)opts * eout;
    printf("nvpl%d,%s,%s,%ld,%.3f,0,%.5f,%.5f,%.1f,%.1f\n", nth, c.kind.c_str(), case_name(c).c_str(),
           c.batch, plan_ms, mn, md, case_flops(c) / mn * 1e-6, bytes / mn * 1e-6);
    fflush(stdout);
    if (pf) fftwf_destroy_plan(pf); if (pd) fftw_destroy_plan(pd);
    fftwf_free(in); fftwf_free(out);
  }
  return 0;
}
