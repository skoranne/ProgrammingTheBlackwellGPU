// gold.h : Gold sequences and their periodic correlation spectrum.
//
// A Gold family of degree n has K = 2^n + 1 binary sequences of period
// N = 2^n - 1: two m-sequences u and v (a "preferred pair", v = u decimated by
// q) and the N sequences u XOR (v cyclically shifted by s).  Gold's theorem
// says that every periodic cross-correlation, and every out-of-phase
// autocorrelation, takes one of three values: -1, -t(n), t(n) - 2, with
// t(n) = 1 + 2^((n+1)/2) for odd n and 1 + 2^((n+2)/2) for n = 2 mod 4.
//
// The program checks the theorem by brute force: for all K*K ordered pairs
// (a, b) and all N shifts k it computes C_ab(k) = sum_t (-1)^(a_t XOR b_{t+k})
// and counts the values.  A sequence is packed 64 chips to a word and stored
// twice in a row ("doubled"), so that the cyclic shift by k is a window that
// starts at bit k:  C_ab(k) = N - 2 * popcount(a XOR window_k(b)).
//
// The same functions are compiled for the host (g++/clang++/nvc++) and the
// device (nvcc): HD = __host__ __device__.
#pragma once
#include <cstdint>
#include <cstdlib>
#include <vector>

#ifdef __CUDACC__
#define HD __host__ __device__
#else
#define HD
#endif

HD inline int gold_popc(uint64_t x) {
#ifdef __CUDA_ARCH__
  return __popcll(x);
#else
  return __builtin_popcountll(x);
#endif
}

// counts of the correlation values: [0] = -1, [1] = -t, [2] = t-2,
// [3] = N (the in-phase autocorrelation peak), [4] = anything else
struct GoldStats {
  unsigned long long c[5];
};

struct GoldParams {
  int n;      // degree
  int N;      // period 2^n - 1
  int K;      // family size 2^n + 1
  int W;      // words per sequence (ceil(N / 64))
  int W2;     // words per doubled sequence (+1 word of padding)
  int t;      // t(n)
  uint64_t lastmask;  // valid bits of the last of the W words
};

// one word of the window of b that starts at bit k
HD inline uint64_t gold_window(const uint64_t *b, int k, int w) {
  int q = (k >> 6) + w, r = k & 63;
  return r ? (b[q] >> r) | (b[q + 1] << (64 - r)) : b[q];
}

// statistics of one ordered pair (i, j) over all N shifts
HD inline void gold_pair(const GoldParams &P, const uint64_t *D, long pair,
                         unsigned *cnt /* [5] */) {
#ifndef GOLD_B_MAJOR
  const uint64_t *a = D + (size_t)(pair / P.K) * P.W2;   // neighbours share a
  const uint64_t *b = D + (size_t)(pair % P.K) * P.W2;
#else
  const uint64_t *a = D + (size_t)(pair % P.K) * P.W2;   // neighbours share b
  const uint64_t *b = D + (size_t)(pair / P.K) * P.W2;
#endif
  for (int k = 0; k < P.N; k++) {
    int ones = 0;
    for (int w = 0; w < P.W - 1; w++) ones += gold_popc(a[w] ^ gold_window(b, k, w));
    ones += gold_popc((a[P.W - 1] ^ gold_window(b, k, P.W - 1)) & P.lastmask);
    int c = P.N - 2 * ones;
    int slot = c == -1 ? 0 : c == -P.t ? 1 : c == P.t - 2 ? 2 : c == P.N ? 3 : 4;
    cnt[slot]++;
  }
}

// ---------------------------------------------------------------- host side
// primitive feedback polynomial (Fibonacci taps) and decimation q per degree
inline bool gold_setup(int n, std::vector<int> &taps, int &q) {
  switch (n) {
    case 5:  taps = {3, 5}; q = 3; return true;
    case 6:  taps = {5, 6}; q = 5; return true;
    case 7:  taps = {6, 7}; q = 3; return true;
    case 9:  taps = {5, 9}; q = 3; return true;
    case 10: taps = {3, 10}; q = 65; return true;   // GPS C/A: G2 = G1 decimated by 65
    case 11: taps = {9, 11}; q = 3; return true;
    default: return false;
  }
}

// m-sequence: Fibonacci LFSR, all-ones start, output = last stage
inline std::vector<uint8_t> gold_mseq(int n, const std::vector<int> &taps) {
  int N = (1 << n) - 1;
  std::vector<uint8_t> r(n, 1), out(N);
  for (int i = 0; i < N; i++) {
    out[i] = r[n - 1];
    uint8_t fb = 0;
    for (int t : taps) fb ^= r[t - 1];
    for (int s = n - 1; s > 0; s--) r[s] = r[s - 1];
    r[0] = fb;
  }
  return out;
}

// the K sequences of the family, packed and doubled: K * W2 words
inline std::vector<uint64_t> gold_family(int n, GoldParams &P) {
  std::vector<int> taps;
  int q;
  if (!gold_setup(n, taps, q)) { P.n = 0; return {}; }
  P.n = n;
  P.N = (1 << n) - 1;
  P.K = (1 << n) + 1;
  P.W = (P.N + 63) / 64;
  P.W2 = (2 * P.N + 63) / 64 + 1;
  P.t = 1 + (1 << ((n + (n % 2 ? 1 : 2)) / 2));
  int tail = P.N - 64 * (P.W - 1);
  P.lastmask = tail == 64 ? ~0ull : ((1ull << tail) - 1);
  std::vector<uint8_t> u = gold_mseq(n, taps), v(P.N);
  for (int i = 0; i < P.N; i++) v[i] = u[(size_t)q * i % P.N];
  std::vector<uint64_t> D((size_t)P.K * P.W2, 0);
  for (int c = 0; c < P.K; c++)
    for (int i = 0; i < 2 * P.N; i++) {
      int t = i % P.N;
      uint8_t bit = c == 0 ? u[t] : c == 1 ? v[t] : u[t] ^ v[(t + c - 2) % P.N];
      if (bit) D[(size_t)c * P.W2 + (i >> 6)] |= 1ull << (i & 63);
    }
  return D;
}

// GPS C/A known-answer test: first 10 chips (octal) of PRN 1..10, IS-GPS-200
inline int gold_gps_check() {
  static const int sel[10][2] = {{2, 6}, {3, 7}, {4, 8}, {5, 9}, {1, 9},
                                 {2, 10}, {1, 8}, {2, 9}, {3, 10}, {2, 3}};
  static const int expect[10] = {01440, 01620, 01710, 01744, 01133,
                                 01455, 01131, 01454, 01626, 01504};
  int bad = 0;
  for (int p = 0; p < 10; p++) {
    uint8_t g1[10], g2[10];
    for (int i = 0; i < 10; i++) g1[i] = g2[i] = 1;
    int first = 0;
    for (int chip = 0; chip < 10; chip++) {
      int c = g1[9] ^ g2[sel[p][0] - 1] ^ g2[sel[p][1] - 1];
      first = (first << 1) | c;
      uint8_t f1 = g1[2] ^ g1[9];
      uint8_t f2 = g2[1] ^ g2[2] ^ g2[5] ^ g2[7] ^ g2[8] ^ g2[9];
      for (int s = 9; s > 0; s--) { g1[s] = g1[s - 1]; g2[s] = g2[s - 1]; }
      g1[0] = f1;
      g2[0] = f2;
    }
    bad += first != expect[p];
  }
  return bad;
}
