// rand_nvpl.cpp : NVPL RAND (multi-threaded library) on the Arm cores, same generators
// and sizes as the host part of curand_bench.cu.
// Build: g++ -O3 -std=c++17 -I$NVPL_ROOT/include rand_nvpl.cpp -L$NVPL_ROOT/lib \
//          -l:libnvpl_rand_mt.so.0 -Wl,-rpath,$NVPL_ROOT/lib -o rand_nvpl
// Run:   ./rand_nvpl 20 5
#include <nvpl_rand.h>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>

static double now_ms() {
  return std::chrono::duration<double, std::milli>(
    std::chrono::steady_clock::now().time_since_epoch()).count();
}
#define NR(x) do { nvplRandStatus_t r = (x); if (r != NVPL_RAND_STATUS_SUCCESS) { \
  printf("# NVPL RAND error %d at %d\n", (int)r, __LINE__); ok = false; } } while (0)

int main(int argc, char **argv) {
  int nth = argc > 1 ? atoi(argv[1]) : 20;
  int rounds = argc > 2 ? atoi(argv[2]) : 5;
  const size_t n = 1UL << 27;
  std::vector<double> buf(n);                  // 1 GiB, room for doubles
  memset(buf.data(), 0, n * 8);
  struct G { const char *name; nvplRandRngType_t t; } gens[] = {
    {"XORWOW", NVPL_RAND_RNG_PSEUDO_XORWOW}, {"MRG32k3a", NVPL_RAND_RNG_PSEUDO_MRG32K3A},
    {"MT19937", NVPL_RAND_RNG_PSEUDO_MT19937}, {"Philox4_32_10", NVPL_RAND_RNG_PSEUDO_PHILOX4_32_10},
    {"PCG", NVPL_RAND_RNG_PSEUDO_PCG}, {"Sobol32", NVPL_RAND_RNG_QUASI_SOBOL32},
    {"ScrSobol32", NVPL_RAND_RNG_QUASI_SCRAMBLED_SOBOL32}};
  const char *dists[] = {"uniform", "normal", "uniform_double"};
  printf("# NVPL RAND, threads %d, rounds %d\n", nth, rounds);
  printf("api,generator,dist,n,setup_ms,min_ms,med_ms,Gsamples_s,mean\n");
  for (G g : gens)
    for (const char *dist : dists) {
      std::string ds(dist);
      bool ok = true;
      float *f = (float *)buf.data(); double *dd = buf.data();
      auto gen1 = [&](nvplRandGenerator_t gen) {
        if (ds == "uniform") NR(nvplRandGenerateUniform(gen, f, n));
        else if (ds == "normal") NR(nvplRandGenerateNormal(gen, f, n, 0.f, 1.f));
        else NR(nvplRandGenerateUniformDouble(gen, dd, n));
      };
      double t0 = now_ms();
      nvplRandGenerator_t gen;
      NR(nvplRandMTCreateGenerator(&gen, g.t, nth));
      if (!ok) { printf("nvpl%d,%s,%s,unsupported\n", nth, g.name, dist); continue; }
      if (g.t < NVPL_RAND_RNG_QUASI_DEFAULT) NR(nvplRandSetPseudoRandomGeneratorSeed(gen, 42ULL));
      gen1(gen);
      double setup = now_ms() - t0;
      std::vector<double> ts;
      for (int r = 0; r < rounds && ok; r++) { double a = now_ms(); gen1(gen); ts.push_back(now_ms() - a); }
      if (!ok) { printf("nvpl%d,%s,%s,failed\n", nth, g.name, dist); nvplRandDestroyGenerator(gen); continue; }
      std::sort(ts.begin(), ts.end());
      double mean = 0;
      for (size_t i = 0; i < (1u << 20); i++) mean += ds == "uniform_double" ? dd[i] : f[i];
      mean /= (1 << 20);
      printf("nvpl%d,%s,%s,%zu,%.2f,%.3f,%.3f,%.3f,%.4f\n", nth, g.name, dist, n, setup, ts[0],
             ts[ts.size() / 2], n / ts[0] * 1e-6, mean);
      fflush(stdout);
      nvplRandDestroyGenerator(gen);
    }
  return 0;
}
