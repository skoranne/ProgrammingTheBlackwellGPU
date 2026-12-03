// power : switching-activity (dynamic power) estimation of a gate netlist by
// bit-parallel random simulation (Chapter 23).  Each word carries 64 input
// patterns through all gates; one GPU thread or one OpenMP iteration per word.
// The netlist is a NAND network in which a gate reads two of the 64 nodes
// before it, so a thread needs only a 64-word window.
#include "bench.h"

HD static inline int popc64(uint64_t x) {
#ifdef __CUDA_ARCH__
  return __popcll(x);
#else
  return __builtin_popcountll(x);
#endif
}

// returns switched capacitance of one word of patterns; *ones gets the number
// of logic-1 values (for static probabilities)
HD static inline uint64_t sim_word(uint64_t word, int gates, uint64_t *ones) {
  uint64_t ring[64];
  for (int k = 0; k < 64; k++) ring[k] = mix64(word * 64 + k);
  uint64_t sw = 0, on = 0;
  for (int g = 0; g < gates; g++) {
    uint64_t r = mix64(0xC0FFEEull + g);  // the netlist: fan-ins and load
    int o1 = 1 + (int)(r & 63), o2 = 1 + (int)((r >> 8) & 63);
    int cap = 1 + (int)((r >> 16) & 7);
    int p = g & 63;
    uint64_t v = ~(ring[(p - o1) & 63] & ring[(p - o2) & 63]);
    ring[p] = v;
    sw += (uint64_t)cap * popc64((v ^ (v >> 1)) & 0x7FFFFFFFFFFFFFFFull);
    on += popc64(v);
  }
  *ones = on;
  return sw;
}

#ifdef __CUDACC__
__global__ void power_k(uint64_t *sw, uint64_t *on, uint32_t words, int gates) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i < words) sw[i] = sim_word(i, gates, &on[i]);
}
#endif

int main(int argc, char **argv) {
  uint32_t words = (uint32_t)arg_or(argc, argv, 1, 1L << 15);
  int gates = (int)arg_or(argc, argv, 2, 1 << 14);
  std::vector<uint64_t> sw(words), on(words);
  double t;
#ifdef __CUDACC__
  uint64_t *ds = dev_alloc<uint64_t>(words), *dn = dev_alloc<uint64_t>(words);
  int bs = 128;
  t = best_of(3, [&] {
    power_k<<<(words + bs - 1) / bs, bs>>>(ds, dn, words, gates);
    to_host(sw.data(), ds, words);
    to_host(on.data(), dn, words);
  });
  const char *v = "gpu";
#else
  t = best_of(2, [&] {
#pragma omp parallel for schedule(static)
    for (long i = 0; i < (long)words; i++) sw[i] = sim_word(i, gates, &on[i]);
  });
  const char *v = "cpu";
#endif
  uint64_t S = 0, O = 0;
  for (uint32_t i = 0; i < words; i++) {
    S += sw[i];
    O += on[i];
  }
  double evals = (double)words * gates;
  fprintf(stderr, "power: mean signal probability %.4f, switched capacitance per pattern %.2f\n",
          (double)O / (evals * 64), (double)S / (words * 63.0));
  report("power", v, words, t, evals * 64, "gate_patterns", (double)(S % 1000000007ull) + (double)(O % 1000003ull));
  return 0;
}
