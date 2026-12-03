// px05_sass_collatz_work.cpp : how many loop iterations collatz_k executes,
// counted per thread and per warp (32 consecutive threads run until the
// longest of them is done).  Host program, no GPU needed.
//   g++ -O2 -o px05_sass_collatz_work px05_sass_collatz_work.cpp && ./px05_sass_collatz_work
#include <cstdint>
#include <cstdio>
static uint32_t collatz_len(uint64_t n) {
  uint32_t s = 0;
  while (n != 1) { n = (n & 1) ? 3 * n + 1 : n >> 1; s++; }
  return s;
}
int main() {
  const uint32_t N = 1u << 24;
  uint64_t threads = 0, warps = 0, blocks = 0, odd = 0;
  uint32_t wmax = 0, bmax = 0, gmax = 0;
  for (uint32_t i = 0; i < N; i++) {
    uint32_t l = i ? collatz_len(i) : 0;
    threads += l;
    if (l > wmax) wmax = l;
    if (l > bmax) bmax = l;
    if (l > gmax) gmax = l;
    if (i % 32 == 31) { warps += wmax; wmax = 0; }
    if (i % 256 == 255) { blocks += bmax; bmax = 0; }
    for (uint64_t n = i; i && n != 1;) { if (n & 1) { odd++; n = 3 * n + 1; } else n >>= 1; }
  }
  printf("start values            %u\n", N);
  printf("iterations, per thread  %llu\n", (unsigned long long)threads);
  printf("  of which odd (3n+1)   %llu\n", (unsigned long long)odd);
  printf("iterations, per warp    %llu  (sum over warps of the longest sequence)\n", (unsigned long long)warps);
  printf("warp iterations x 32    %llu\n", (unsigned long long)(32 * warps));
  printf("ratio                   %.3f\n", 32.0 * warps / threads);
  printf("sum over blocks of the longest sequence %llu\n", (unsigned long long)blocks);
  printf("longest sequence        %u\n", gmax);
  return 0;
}
