// curand_bench.cu : cuRAND on the GB10.
//   host  : host API, every generator, uniform / normal float and uniform double,
//           setup time (create + seed + first call) and sustained rate
//   device: device API, Monte Carlo estimate of pi; curand_init cost and draw rate per
//           state type (XORWOW, Philox4_32_10, MRG32k3a)
// Build: nvcc -O3 -std=c++17 -arch=sm_121 curand_bench.cu -lcurand -o curand_bench
#include <curand.h>
#include <curand_kernel.h>
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <algorithm>
#include <chrono>

#define CK(x) do { cudaError_t e = (x); if (e != cudaSuccess) { \
  fprintf(stderr, "CUDA %s at %d\n", cudaGetErrorString(e), __LINE__); exit(1);} } while (0)
#define CR(x) do { curandStatus_t r = (x); if (r != CURAND_STATUS_SUCCESS) { \
  fprintf(stderr, "cuRAND error %d at %d\n", (int)r, __LINE__); exit(1);} } while (0)

static double now_ms() {
  return std::chrono::duration<double, std::milli>(
    std::chrono::steady_clock::now().time_since_epoch()).count();
}

// ---- device API: Monte Carlo pi --------------------------------------------------
template <class S> __global__ void init_k(S *st, unsigned long long seed) {
  int id = blockIdx.x * blockDim.x + threadIdx.x;
  curand_init(seed, id, 0, &st[id]);          // one subsequence per thread
}
template <class S> __global__ void pi_k(S *st, int draws, unsigned long long *hits) {
  int id = blockIdx.x * blockDim.x + threadIdx.x;
  S s = st[id];
  unsigned int c = 0;
  for (int i = 0; i < draws; i++) {
    float x = curand_uniform(&s), y = curand_uniform(&s);
    c += (x * x + y * y <= 1.0f);
  }
  st[id] = s;
  atomicAdd(hits, (unsigned long long)c);
}
template <class S> void device_case(const char *name, int nthreads, int draws, int rounds) {
  S *st; unsigned long long *hits;
  CK(cudaMalloc(&st, sizeof(S) * nthreads)); CK(cudaMalloc(&hits, 8));
  int B = 256, G = nthreads / B;
  std::vector<double> ti, tg;
  cudaEvent_t e0, e1, e2; cudaEventCreate(&e0); cudaEventCreate(&e1); cudaEventCreate(&e2);
  unsigned long long h = 0;
  for (int r = 0; r < rounds + 1; r++) {
    CK(cudaMemset(hits, 0, 8));
    cudaEventRecord(e0);
    init_k<S><<<G, B>>>(st, 1234ULL + r);
    cudaEventRecord(e1);
    pi_k<S><<<G, B>>>(st, draws, hits);
    cudaEventRecord(e2); CK(cudaEventSynchronize(e2));
    float a, b; cudaEventElapsedTime(&a, e0, e1); cudaEventElapsedTime(&b, e1, e2);
    if (r) { ti.push_back(a); tg.push_back(b); }   // round 0 = warm-up
    CK(cudaMemcpy(&h, hits, 8, cudaMemcpyDeviceToHost));
  }
  std::sort(ti.begin(), ti.end()); std::sort(tg.begin(), tg.end());
  double samples = 2.0 * nthreads * (double)draws;
  double pi = 4.0 * (double)h / (samples / 2.0);
  printf("device,%s,%d,%d,%.3f,%.3f,%.2f,%.7f,%zu\n", name, nthreads, draws, ti[0], tg[0],
         samples / tg[0] * 1e-6, pi, sizeof(S));
  cudaFree(st); cudaFree(hits);
}

// ---- host API ------------------------------------------------------------------------
struct G { const char *name; curandRngType_t t; };

int main(int argc, char **argv) {
  std::string part = argc > 1 ? argv[1] : "all";
  int rounds = argc > 2 ? atoi(argv[2]) : 7;
  int ver; curandGetVersion(&ver);
  printf("# cuRAND version %d, rounds %d\n", ver, rounds);
  if (part == "host" || part == "all") {
    const size_t n = 1UL << 27;                  // 134 M samples = 512 MiB in float
    float *d; CK(cudaMalloc(&d, n * 8));
    G gens[] = {{"XORWOW", CURAND_RNG_PSEUDO_XORWOW}, {"MRG32k3a", CURAND_RNG_PSEUDO_MRG32K3A},
                {"MTGP32", CURAND_RNG_PSEUDO_MTGP32}, {"MT19937", CURAND_RNG_PSEUDO_MT19937},
                {"Philox4_32_10", CURAND_RNG_PSEUDO_PHILOX4_32_10}, {"Sobol32", CURAND_RNG_QUASI_SOBOL32},
                {"ScrSobol32", CURAND_RNG_QUASI_SCRAMBLED_SOBOL32}};
    const char *dists[] = {"uniform", "normal", "uniform_double"};
    printf("api,generator,dist,n,setup_ms,min_ms,med_ms,Gsamples_s,mean\n");
    for (G g : gens)
      for (const char *dist : dists) {
        std::string ds(dist);
        auto gen1 = [&](curandGenerator_t gen) {
          if (ds == "uniform") CR(curandGenerateUniform(gen, d, n));
          else if (ds == "normal") CR(curandGenerateNormal(gen, d, n, 0.f, 1.f));
          else CR(curandGenerateUniformDouble(gen, (double *)d, n));
        };
        CK(cudaDeviceSynchronize());
        double t0 = now_ms();
        curandGenerator_t gen;
        CR(curandCreateGenerator(&gen, g.t));
        if (g.t < CURAND_RNG_QUASI_DEFAULT) CR(curandSetPseudoRandomGeneratorSeed(gen, 42ULL));
        gen1(gen); CK(cudaDeviceSynchronize());
        double setup = now_ms() - t0;
        std::vector<double> ts;
        cudaEvent_t e0, e1; cudaEventCreate(&e0); cudaEventCreate(&e1);
        for (int r = 0; r < rounds; r++) {
          cudaEventRecord(e0); gen1(gen); cudaEventRecord(e1); CK(cudaEventSynchronize(e1));
          float ms; cudaEventElapsedTime(&ms, e0, e1); ts.push_back(ms);
        }
        std::sort(ts.begin(), ts.end());
        // sample mean of the first 1M values as a sanity check
        std::vector<double> hb(1 << 20);
        double mean = 0;
        if (ds == "uniform_double") { CK(cudaMemcpy(hb.data(), d, 8 << 20, cudaMemcpyDeviceToHost)); for (double v : hb) mean += v; }
        else { std::vector<float> hf(1 << 20); CK(cudaMemcpy(hf.data(), d, 4 << 20, cudaMemcpyDeviceToHost)); for (float v : hf) mean += v; }
        mean /= (1 << 20);
        printf("host,%s,%s,%zu,%.2f,%.3f,%.3f,%.2f,%.4f\n", g.name, dist, n, setup, ts[0], ts[ts.size() / 2],
               n / ts[0] * 1e-6, mean);
        fflush(stdout);
        curandDestroyGenerator(gen);
      }
    cudaFree(d);
  }
  if (part == "device" || part == "all") {
    printf("api,state,threads,draws,init_ms,gen_ms,Gsamples_s,pi,state_bytes\n");
    for (int nt : {1 << 16, 1 << 20}) {
      int draws = (int)((1L << 30) / nt / 2);    // 2^30 uniforms per launch
      device_case<curandStateXORWOW_t>("XORWOW", nt, draws, rounds);
      device_case<curandStatePhilox4_32_10_t>("Philox4_32_10", nt, draws, rounds);
      device_case<curandStateMRG32k3a_t>("MRG32k3a", nt, draws, rounds);
    }
  }
  return 0;
}
