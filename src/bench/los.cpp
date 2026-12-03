// los : line-of-sight (viewshed) on a digital elevation model (Chapter 16).
// For every observer and every target cell the ray is walked with an integer
// Bresenham interpolation; the target is visible when no terrain sample rises
// above the sight line.  All arithmetic is integer, so CPU and GPU agree bit
// for bit.
#include "bench.h"

// returns (steps examined << 1) | visible
HD static inline uint32_t los_ray(const uint16_t *H, int n, int ox, int oy,
                                  int ho, int tx, int ty) {
  int dx = tx - ox, dy = ty - oy;
  int ax = dx < 0 ? -dx : dx, ay = dy < 0 ? -dy : dy;
  int sx = dx > 0 ? 1 : -1, sy = dy > 0 ? 1 : -1;
  int steps = ax > ay ? ax : ay;
  if (steps < 2) return 1;
  int dh = (int)H[(size_t)ty * n + tx] - ho;
  int x = ox, y = oy, err = 0;
  if (ax >= ay) {
    for (int s = 1; s < steps; s++) {
      x += sx;
      err += 2 * ay;
      if (err > ax) {
        y += sy;
        err -= 2 * ax;
      }
      if (((int)H[(size_t)y * n + x] - ho) * steps > dh * s)
        return (uint32_t)s << 1;
    }
  } else {
    for (int s = 1; s < steps; s++) {
      y += sy;
      err += 2 * ax;
      if (err > ay) {
        x += sx;
        err -= 2 * ay;
      }
      if (((int)H[(size_t)y * n + x] - ho) * steps > dh * s)
        return (uint32_t)s << 1;
    }
  }
  return ((uint32_t)(steps - 1) << 1) | 1;
}

#ifdef __CUDACC__
// one thread per target cell; a block adds its counts to one slot
__global__ void los_k(const uint16_t *H, int n, int ox, int oy, int ho,
                      unsigned long long *vis, unsigned long long *work) {
  int tx = blockIdx.x * blockDim.x + threadIdx.x;
  int ty = blockIdx.y * blockDim.y + threadIdx.y;
  if (tx >= n || ty >= n) return;
  uint32_t r = los_ray(H, n, ox, oy, ho, tx, ty);
  int b = blockIdx.y * gridDim.x + blockIdx.x;
  if (r & 1) atomicAdd(&vis[b], 1ull);
  atomicAdd(&work[b], (unsigned long long)(r >> 1));
}
#endif

int main(int argc, char **argv) {
  int n = (int)arg_or(argc, argv, 1, 2048);
  int K = (int)arg_or(argc, argv, 2, 4);
  // terrain: integer value noise on a 64-cell lattice, bilinear, plus roughness
  const int G = 64;
  int gn = n / G + 2;
  std::vector<int> lat((size_t)gn * gn);
  for (size_t i = 0; i < lat.size(); i++) lat[i] = (int)(mix64(i + 77) % 1500);
  std::vector<uint16_t> H((size_t)n * n);
#pragma omp parallel for
  for (int y = 0; y < n; y++)
    for (int x = 0; x < n; x++) {
      int cx = x / G, cy = y / G, fx = x % G, fy = y % G;
      int a = lat[(size_t)cy * gn + cx], b = lat[(size_t)cy * gn + cx + 1];
      int c = lat[(size_t)(cy + 1) * gn + cx],
          d = lat[(size_t)(cy + 1) * gn + cx + 1];
      int top = a * (G - fx) + b * fx, bot = c * (G - fx) + d * fx;
      int v = (top * (G - fy) + bot * fy) / (G * G);
      H[(size_t)y * n + x] =
          (uint16_t)(100 + v + (int)(mix64((uint64_t)y * n + x) % 3));
    }
  std::vector<int> ox(K), oy(K), ho(K);
  for (int k = 0; k < K; k++) {
    ox[k] = (int)(mix64(1000 + k) % n);
    oy[k] = (int)(mix64(2000 + k) % n);
    ho[k] = H[(size_t)oy[k] * n + ox[k]] + 30;  // a 30 m mast
  }
  unsigned long long vis = 0, work = 0;
  double t;
#ifdef __CUDACC__
  uint16_t *dH = dev_alloc<uint16_t>((size_t)n * n);
  to_dev(dH, H.data(), (size_t)n * n);
  dim3 bs(16, 16), grid((n + 15) / 16, (n + 15) / 16);
  size_t nb = (size_t)grid.x * grid.y;
  unsigned long long *dv = dev_alloc<unsigned long long>(nb),
                     *dw = dev_alloc<unsigned long long>(nb);
  std::vector<unsigned long long> hv(nb), hw(nb);
  t = best_of(3, [&] {
    CK(cudaMemset(dv, 0, nb * 8));
    CK(cudaMemset(dw, 0, nb * 8));
    for (int k = 0; k < K; k++)
      los_k<<<grid, bs>>>(dH, n, ox[k], oy[k], ho[k], dv, dw);
    to_host(hv.data(), dv, nb);
    to_host(hw.data(), dw, nb);
  });
  for (size_t i = 0; i < nb; i++) {
    vis += hv[i];
    work += hw[i];
  }
  const char *v = "gpu";
#else
  t = best_of(2, [&] {
    // reduction variables are locals of this lambda: g++ 7 loses updates
    // when the reduction is on a variable captured by reference
    unsigned long long v = 0, w = 0;
    const uint16_t *Hp = H.data();
    for (int k = 0; k < K; k++) {
#pragma omp parallel for schedule(dynamic, 8) reduction(+ : v, w)
      for (int ty = 0; ty < n; ty++)
        for (int tx = 0; tx < n; tx++) {
          uint32_t r = los_ray(Hp, n, ox[k], oy[k], ho[k], tx, ty);
          v += r & 1;
          w += r >> 1;
        }
    }
    vis = v;
    work = w;
  });
  const char *v = "cpu";
#endif
  fprintf(stderr, "los: %d observers, %.2f%% of cells visible, %.1f steps/ray\n",
          K, 100.0 * vis / ((double)K * n * n), (double)work / ((double)K * n * n));
  report("los", v, n, t, (double)work, "steps", (double)vis * 1e3 + (double)(work % 1000));
  return 0;
}
