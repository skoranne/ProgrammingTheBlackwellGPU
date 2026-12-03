// px04_loadptx : load a PTX text file with the CUDA driver API, launch the
// three hand-written triad kernels of px04_hand.ptx and compare their results
// bit for bit with a fused and an unfused computation on the host.
//   g++ -O2 -I/usr/local/cuda/include px04_loadptx.cpp -o px04_loadptx \
//       -L/usr/local/cuda/lib64 -lcuda
//   ./px04_loadptx px04_hand.ptx
#include <cuda.h>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

#define CK(x)                                                        \
  do {                                                               \
    CUresult r_ = (x);                                               \
    if (r_ != CUDA_SUCCESS) {                                        \
      const char *s_ = 0;                                            \
      cuGetErrorString(r_, &s_);                                     \
      fprintf(stderr, "%s failed: %s\n", #x, s_ ? s_ : "?");         \
      exit(1);                                                       \
    }                                                                \
  } while (0)

static double now() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}
static uint64_t mix64(uint64_t x) {  // as in bench.h
  x += 0x9E3779B97F4A7C15ull;
  x = (x ^ (x >> 30)) * 0xBF58476D1CE4E5B9ull;
  x = (x ^ (x >> 27)) * 0x94D049BB133111EBull;
  return x ^ (x >> 31);
}
static size_t differ(const std::vector<double> &x, const std::vector<double> &y) {
  size_t d = 0;
  for (size_t i = 0; i < x.size(); i++) d += memcmp(&x[i], &y[i], 8) != 0;
  return d;
}

int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr, "usage: %s file.ptx\n", argv[0]); return 2; }
  FILE *f = fopen(argv[1], "rb");
  if (!f) { perror(argv[1]); return 2; }
  std::string ptx;
  char buf[4096];
  size_t k;
  while ((k = fread(buf, 1, sizeof buf, f)) > 0) ptx.append(buf, k);
  fclose(f);

  CUdevice dev;
  CUcontext ctx;
  CK(cuInit(0));
  CK(cuDeviceGet(&dev, 0));
  CK(cuDevicePrimaryCtxRetain(&ctx, dev));
  CK(cuCtxSetCurrent(ctx));

  CUmodule mod;
  double t0 = now();
  CK(cuModuleLoadData(&mod, ptx.c_str()));  // the driver compiles the text
  double tload = now() - t0;
  printf("cuModuleLoadData: %zu bytes of PTX compiled in %.3f ms\n", ptx.size(),
         tload * 1e3);

  const size_t n = 1 << 20;
  const double s = 1.0 / 3.0;
  std::vector<double> b(n), c(n), fused(n), unfused(n), a(n);
  for (size_t i = 0; i < n; i++) {
    b[i] = (double)(mix64(i) >> 11) * (1.0 / 9007199254740992.0);
    c[i] = (double)(mix64(i + n) >> 11) * (1.0 / 9007199254740992.0);
    fused[i] = std::fma(s, c[i], b[i]);
    volatile double p = s * c[i];  // force the product to be rounded
    unfused[i] = p + b[i];
  }
  printf("host: fused and unfused results differ in %zu of %zu elements\n",
         differ(fused, unfused), n);

  CUdeviceptr da, db, dc;
  CK(cuMemAlloc(&da, n * 8));
  CK(cuMemAlloc(&db, n * 8));
  CK(cuMemAlloc(&dc, n * 8));
  CK(cuMemcpyHtoD(db, b.data(), n * 8));
  CK(cuMemcpyHtoD(dc, c.data(), n * 8));

  const char *names[3] = {"triad_fused", "triad_unfused", "triad_default"};
  unsigned bs = 256, grid = (unsigned)((n + bs - 1) / bs);
  uint64_t nn = n;
  double ss = s;
  void *args[5] = {&da, &db, &dc, &ss, &nn};
  for (int v = 0; v < 3; v++) {
    CUfunction fn;
    CK(cuModuleGetFunction(&fn, mod, names[v]));
    CK(cuMemsetD8(da, 0, n * 8));
    CK(cuLaunchKernel(fn, grid, 1, 1, bs, 1, 1, 0, 0, args, 0));
    CK(cuCtxSynchronize());
    CK(cuMemcpyDtoH(a.data(), da, n * 8));
    printf("%-14s differs from host fused in %7zu, from host unfused in %7zu elements\n",
           names[v], differ(a, fused), differ(a, unfused));
  }
  CK(cuModuleUnload(mod));
  CK(cuDevicePrimaryCtxRelease(dev));
  return 0;
}
