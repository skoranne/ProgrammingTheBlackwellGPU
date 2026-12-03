/* px06_chunk.c : the loop of src/bench/pi.cpp and the Collatz loop as plain C,
   for reading the LLVM IR that clang emits for a CPU target.
   clang -O1 -S -emit-llvm px06_chunk.c -o px06_chunk_host_O1.ll            */
#include <stdint.h>
#define CHUNK (1 << 14)

double chunk_sum(uint64_t c, double h) {
  double s = 0;
  uint64_t i0 = c * CHUNK;
  for (int i = 0; i < CHUNK; i++) {
    double x = ((double)(i0 + i) + 0.5) * h;
    s += 4.0 / (1.0 + x * x);
  }
  return s;
}

uint32_t collatz_len(uint64_t n) {
  uint32_t s = 0;
  while (n != 1) {
    n = (n & 1) ? 3 * n + 1 : n >> 1;
    s++;
  }
  return s;
}

void triad(double *a, const double *b, const double *c, double s, uint64_t i) {
  a[i] = b[i] + s * c[i];
}
