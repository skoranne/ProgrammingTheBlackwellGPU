// px01_execution_diverge.cpp : the cost of branch divergence, measured directly.
// Part 1: a synthetic kernel in which every thread alternates between two
//         paths, A and B; a per-thread bit sets the phase.  "mixed": k of the
//         32 lanes of every warp are out of phase with the others.  "grouped":
//         the same number of threads out of phase, but whole warps at a time.
// Part 2: the Collatz kernel of Chapter 10 with the start values in natural
//         order, sorted by sequence length, and shuffled.
// Build: nvcc -O3 -std=c++14 -arch=sm_121 -x cu px01_execution_diverge.cpp -o px01_diverge
#include <algorithm>
#include <chrono>
#include <cstdint>
#include <cstdio>
#include <vector>
#include <cuda_runtime.h>
static double now() { using namespace std::chrono; return duration<double>(steady_clock::now().time_since_epoch()).count(); }
static uint64_t mix64(uint64_t x) {
  x += 0x9E3779B97F4A7C15ull; x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;
  x = (x ^ (x >> 27)) * 0x94D049BB133111EBull; return x ^ (x >> 31);
}

// ---- part 1 ---------------------------------------------------------------
// path A: 24 rounds of a xorshift step; path B: 8 rounds of a linear
// congruential step.  The paths are loops whose trip count is read from
// memory, so that the compiler cannot turn the branch into a select.
__global__ void div_k(uint32_t *out, const uint8_t *sel, const int *rounds, int iters, int n) {
  int i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  uint32_t x = (uint32_t)i * 2654435761u + 1u;
  const int ra = rounds[0], rb = rounds[1];
  const uint8_t s = sel[i];
  for (int it = 0; it < iters; it++) {
    if ((s ^ (it & 1)) & 1) {        // lanes with s=1 take A on even, B on odd iterations
      for (int r = 0; r < ra; r++) { x ^= x << 13; x ^= x >> 17; x ^= x << 5; }
    } else {
      for (int r = 0; r < rb; r++) { x = x * 1664525u + 1013904223u; x ^= x >> 15; }
    }
  }
  out[i] = x;
}
// one configuration: upload the phase bits, warm up, best of 5 timed launches,
// checksum of the results
static double run_div(uint32_t *dout, uint8_t *dsel, int *dr, const std::vector<uint8_t> &sel, int iters, int n, uint64_t *chk) {
  cudaMemcpy(dsel, sel.data(), n, cudaMemcpyHostToDevice);
  const int bs = 256;
  div_k<<<(n + bs - 1) / bs, bs>>>(dout, dsel, dr, iters, n); cudaDeviceSynchronize();
  double best = 1e300;
  for (int r = 0; r < 5; r++) { double t = now(); div_k<<<(n + bs - 1) / bs, bs>>>(dout, dsel, dr, iters, n); cudaDeviceSynchronize(); t = now() - t; if (t < best) best = t; }
  std::vector<uint32_t> o(n); cudaMemcpy(o.data(), dout, n * 4, cudaMemcpyDeviceToHost);
  uint64_t c = 0; for (int i = 0; i < n; i++) c += o[i]; *chk = c;
  return best;
}

// ---- part 2 ---------------------------------------------------------------
__global__ void collatz_idx_k(uint16_t *len, const uint32_t *start, uint32_t n) {
  uint32_t i = blockIdx.x * blockDim.x + threadIdx.x;
  if (i >= n) return;
  uint64_t v = start[i]; uint32_t s = 0;
  while (v != 1) { v = (v & 1) ? 3 * v + 1 : v >> 1; s++; }
  len[i] = (uint16_t)s;
}
static double run_collatz(uint16_t *dlen, uint32_t *dstart, const std::vector<uint32_t> &start, std::vector<uint16_t> &len, int bs) {
  uint32_t n = (uint32_t)start.size();
  cudaMemcpy(dstart, start.data(), (size_t)n * 4, cudaMemcpyHostToDevice);
  collatz_idx_k<<<(n + bs - 1) / bs, bs>>>(dlen, dstart, n); cudaDeviceSynchronize();
  double best = 1e300;
  for (int r = 0; r < 5; r++) { double t = now(); collatz_idx_k<<<(n + bs - 1) / bs, bs>>>(dlen, dstart, n); cudaDeviceSynchronize(); t = now() - t; if (t < best) best = t; }
  cudaMemcpy(len.data(), dlen, (size_t)n * 2, cudaMemcpyDeviceToHost);
  return best;
}
// lane-steps a warp-synchronous machine executes: every group of g consecutive
// threads runs for as long as its longest member
static double group_steps(const std::vector<uint16_t> &len, int g) {
  double s = 0; size_t n = len.size();
  for (size_t i = 0; i < n; i += g) { uint16_t m = 0; for (size_t j = i; j < i + g && j < n; j++) m = std::max(m, len[j]); s += (double)m * g; }
  return s;
}

int main(int argc, char **argv) {
  int iters = argc > 1 ? atoi(argv[1]) : 400;
  // part 1
  {
    const int n = 1 << 21;
    uint32_t *dout; uint8_t *dsel; int *dr; int rounds[2] = {24, 8};
    cudaMalloc(&dout, n * 4); cudaMalloc(&dsel, n); cudaMalloc(&dr, 8);
    cudaMemcpy(dr, rounds, 8, cudaMemcpyHostToDevice);
    std::vector<uint8_t> sel(n);
    for (int k = 0; k <= 32; k += (k < 4 || k >= 28) ? 1 : 4) {
      uint64_t c1, c2;
      for (int i = 0; i < n; i++) sel[i] = (i % 32) < k;            // mixed
      double tm = run_div(dout, dsel, dr, sel, iters, n, &c1);
      for (int i = 0; i < n; i++) sel[i] = ((i / 32) % 32) < k;     // grouped
      double tg = run_div(dout, dsel, dr, sel, iters, n, &c2);
      printf("RESULT exp=diverge k=%d mixed=%.6f grouped=%.6f ratio=%.3f\n", k, tm, tg, tm / tg);
    }
    cudaFree(dout); cudaFree(dsel); cudaFree(dr);
  }
  // part 2
  {
    const uint32_t n = 1u << 24;
    uint16_t *dlen; uint32_t *dstart; cudaMalloc(&dlen, (size_t)n * 2); cudaMalloc(&dstart, (size_t)n * 4);
    std::vector<uint32_t> nat(n), srt(n), shf(n); std::vector<uint16_t> len(n), l2(n);
    for (uint32_t i = 0; i < n; i++) nat[i] = i ? i : 1;            // value 0 replaced by 1
    double tn = run_collatz(dlen, dstart, nat, len, 256);
    double total = 0; for (uint32_t i = 0; i < n; i++) total += len[i];
    double w_nat = group_steps(len, 32), b_nat = group_steps(len, 256);
    // warps active / warp slots held, if a block holds its 8 warp slots until its last warp ends
    double occ_nat = (w_nat / 32) / (b_nat / 32);
    // counting sort of the start values by length
    { std::vector<uint32_t> cnt(65537, 0); for (uint32_t i = 0; i < n; i++) cnt[len[i] + 1]++;
      for (int k = 0; k < 65536; k++) cnt[k + 1] += cnt[k];
      for (uint32_t i = 0; i < n; i++) srt[cnt[len[i]]++] = nat[i]; }
    shf = nat; for (uint32_t i = n - 1; i > 0; i--) { uint32_t j = (uint32_t)(mix64(i) % (i + 1)); std::swap(shf[i], shf[j]); }
    double ts = run_collatz(dlen, dstart, srt, l2, 256);
    double w_srt = group_steps(l2, 32), b_srt = group_steps(l2, 256);
    double th = run_collatz(dlen, dstart, shf, l2, 256);
    double w_shf = group_steps(l2, 32), b_shf = group_steps(l2, 256);
    printf("RESULT exp=collatz n=%u total_steps=%.0f\n", n, total);
    printf("RESULT exp=collatz order=natural  seconds=%.6f warp_lane_steps=%.0f useful=%.4f block_lane_steps=%.0f warp_over_block=%.4f\n", tn, w_nat, total / w_nat, b_nat, occ_nat);
    printf("RESULT exp=collatz order=sorted   seconds=%.6f warp_lane_steps=%.0f useful=%.4f block_lane_steps=%.0f warp_over_block=%.4f\n", ts, w_srt, total / w_srt, b_srt, w_srt / b_srt);
    printf("RESULT exp=collatz order=shuffled seconds=%.6f warp_lane_steps=%.0f useful=%.4f block_lane_steps=%.0f warp_over_block=%.4f\n", th, w_shf, total / w_shf, b_shf, w_shf / b_shf);
    for (int bs = 32; bs <= 1024; bs *= 2) {
      double t = run_collatz(dlen, dstart, nat, l2, bs);
      printf("RESULT exp=collatz order=natural blocksize=%d seconds=%.6f\n", bs, t);
    }
  }
  return 0;
}
