// fplan : floorplanning with sequence pairs (Chapter 21).  Many independent
// annealing chains (threshold accepting, integer arithmetic only); one GPU
// thread or one OpenMP iteration per chain.
#include "bench.h"

#define NBLK 20

// bounding-box area of the packing encoded by the sequence pair (gp, gm)
HD static inline int sp_area(const uint8_t *gp, const uint8_t *gm,
                             const uint8_t *w, const uint8_t *h) {
  uint8_t pp[NBLK];
  int X[NBLK], Y[NBLK];
  for (int i = 0; i < NBLK; i++) pp[gp[i]] = (uint8_t)i;
  int W = 0, Hh = 0;
  for (int i = 0; i < NBLK; i++) {
    int b = gm[i], x = 0, y = 0;
    for (int k = 0; k < i; k++) {
      int a = gm[k];
      if (pp[a] < pp[b]) {  // a before b in both sequences: a is left of b
        int v = X[a] + w[a];
        x = v > x ? v : x;
      } else {              // a after b in gp, before in gm: a is below b
        int v = Y[a] + h[a];
        y = v > y ? v : y;
      }
    }
    X[b] = x;
    Y[b] = y;
    W = x + w[b] > W ? x + w[b] : W;
    Hh = y + h[b] > Hh ? y + h[b] : Hh;
  }
  return W * Hh;
}

HD static inline uint32_t anneal(uint32_t chain, int moves, const uint8_t *w,
                                 const uint8_t *h) {
  uint8_t gp[NBLK], gm[NBLK];
  uint64_t s = (uint64_t)chain << 32;
  for (int i = 0; i < NBLK; i++) gp[i] = gm[i] = (uint8_t)i;
  for (int i = NBLK - 1; i > 0; i--) {  // random start
    int j = (int)(mix64(s++) % (i + 1));
    uint8_t t = gp[i]; gp[i] = gp[j]; gp[j] = t;
    j = (int)(mix64(s++) % (i + 1));
    t = gm[i]; gm[i] = gm[j]; gm[j] = t;
  }
  int cur = sp_area(gp, gm, w, h), best = cur;
  for (int m = 0; m < moves; m++) {
    uint64_t r = mix64(s++);
    int i = (int)(r % NBLK), j = (int)((r >> 16) % NBLK);
    int which = (int)((r >> 32) % 3);
    uint8_t t;
    if (which != 1) { t = gp[i]; gp[i] = gp[j]; gp[j] = t; }
    if (which != 0) { t = gm[i]; gm[i] = gm[j]; gm[j] = t; }
    int a = sp_area(gp, gm, w, h);
    int thr = (int)(48ll * (moves - m) / moves);
    if (a - cur <= thr) {
      cur = a;
      if (a < best) best = a;
    } else {  // undo
      if (which != 1) { t = gp[i]; gp[i] = gp[j]; gp[j] = t; }
      if (which != 0) { t = gm[i]; gm[i] = gm[j]; gm[j] = t; }
    }
  }
  return (uint32_t)best;
}

#ifdef __CUDACC__
__global__ void fplan_k(uint32_t *best, int chains, int moves, const uint8_t *w,
                        const uint8_t *h) {
  int c = blockIdx.x * blockDim.x + threadIdx.x;
  if (c < chains) best[c] = anneal(c, moves, w, h);
}
#endif

int main(int argc, char **argv) {
  int chains = (int)arg_or(argc, argv, 1, 2048);
  int moves = (int)arg_or(argc, argv, 2, 2000);
  uint8_t w[NBLK], h[NBLK];
  int total = 0;
  for (int i = 0; i < NBLK; i++) {
    w[i] = (uint8_t)(2 + mix64(300 + i) % 14);
    h[i] = (uint8_t)(2 + mix64(400 + i) % 14);
    total += w[i] * h[i];
  }
  std::vector<uint32_t> best(chains);
  double t;
#ifdef __CUDACC__
  uint32_t *db = dev_alloc<uint32_t>(chains);
  uint8_t *dw = dev_alloc<uint8_t>(NBLK), *dh = dev_alloc<uint8_t>(NBLK);
  to_dev(dw, w, NBLK);
  to_dev(dh, h, NBLK);
  int bs = 64;
  t = best_of(3, [&] {
    fplan_k<<<(chains + bs - 1) / bs, bs>>>(db, chains, moves, dw, dh);
    to_host(best.data(), db, chains);
  });
  const char *v = "gpu";
#else
  t = best_of(2, [&] {
#pragma omp parallel for schedule(dynamic, 4)
    for (int c = 0; c < chains; c++) best[c] = anneal(c, moves, w, h);
  });
  const char *v = "cpu";
#endif
  uint32_t mn = ~0u;
  double sum = 0;
  for (uint32_t b : best) {
    mn = std::min(mn, b);
    sum += b;
  }
  fprintf(stderr, "fplan: block area %d, best floorplan %u (%.1f%% dead space), mean %.1f\n",
          total, mn, 100.0 * (mn - total) / mn, sum / chains);
  report("fplan", v, chains, t, (double)chains * moves, "moves", sum + mn);
  return 0;
}
