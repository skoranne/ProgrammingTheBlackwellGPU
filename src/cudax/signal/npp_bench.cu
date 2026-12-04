// npp_bench.cu : five NPP image primitives on a synthetic 3840x2160 RGB image (GB10).
// Build: nvcc -O3 -std=c++17 -arch=sm_121 npp_bench.cu -lnppc -lnppicc -lnppif -lnppig -lnppist -lnppisu -o npp_bench
// Run:   ./npp_bench 9   -> CSV: op,width,height,min_ms,med_ms,Mpix_s,checksum
#include <npp.h>
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <string>
#include <functional>
#include <algorithm>

#define CK(x) do { cudaError_t e = (x); if (e != cudaSuccess) { \
  fprintf(stderr, "CUDA %s at %d\n", cudaGetErrorString(e), __LINE__); exit(1);} } while (0)
#define CN(x) do { NppStatus s = (x); if (s != NPP_SUCCESS) { \
  fprintf(stderr, "NPP status %d at %d\n", (int)s, __LINE__); exit(1);} } while (0)

int main(int argc, char **argv) {
  int rounds = argc > 1 ? atoi(argv[1]) : 9;
  const int W = 3840, H = 2160, W2 = 1920, H2 = 1080;
  // NPP in CUDA 13 has only the _Ctx entry points: the stream context is filled by hand
  NppStreamContext ctx = {};
  cudaDeviceProp pr; CK(cudaGetDeviceProperties(&pr, 0));
  ctx.hStream = 0; ctx.nCudaDeviceId = 0;
  ctx.nMultiProcessorCount = pr.multiProcessorCount;
  ctx.nMaxThreadsPerMultiProcessor = pr.maxThreadsPerMultiProcessor;
  ctx.nMaxThreadsPerBlock = pr.maxThreadsPerBlock; ctx.nSharedMemPerBlock = pr.sharedMemPerBlock;
  ctx.nCudaDevAttrComputeCapabilityMajor = pr.major; ctx.nCudaDevAttrComputeCapabilityMinor = pr.minor;
  const NppLibraryVersion *v = nppGetLibVersion();
  printf("# NPP %d.%d.%d, image %dx%d RGB8, rounds %d\n", v->major, v->minor, v->build, W, H, rounds);

  // synthetic image: smooth gradients, a few discs and pseudo-random texture
  std::vector<Npp8u> h((size_t)W * H * 3);
  unsigned s = 12345;
  for (int y = 0; y < H; y++)
    for (int x = 0; x < W; x++) {
      s = s * 1664525u + 1013904223u;
      int tex = (s >> 24) & 31;
      bool disc = ((x - 1200) * (x - 1200) + (y - 900) * (y - 900)) < 400 * 400;
      Npp8u *p = &h[((size_t)y * W + x) * 3];
      p[0] = (Npp8u)std::min(255, (x * 200 / W) + tex + (disc ? 40 : 0));
      p[1] = (Npp8u)std::min(255, (y * 200 / H) + tex);
      p[2] = (Npp8u)std::min(255, 128 + (int)(60 * sin(x * 0.01) * cos(y * 0.013)) + tex);
    }
  int sRGB, sRGB2, sG, sG2;
  Npp8u *rgb = nppiMalloc_8u_C3(W, H, &sRGB), *out = nppiMalloc_8u_C3(W, H, &sRGB2);
  Npp8u *gray = nppiMalloc_8u_C1(W, H, &sG), *g2 = nppiMalloc_8u_C1(W, H, &sG2);
  Npp8u *small; int sS; small = nppiMalloc_8u_C3(W2, H2, &sS);
  CK(cudaMemcpy2D(rgb, sRGB, h.data(), W * 3, W * 3, H, cudaMemcpyHostToDevice));
  Npp32s *hist; CK(cudaMalloc(&hist, 257 * sizeof(Npp32s)));
  size_t hbs; NppiSize full = {W, H}, inner = {W - 4, H - 4};
  CN(nppiHistogramEvenGetBufferSize_8u_C1R_Ctx(full, 257, &hbs, ctx));
  Npp8u *hbuf; CK(cudaMalloc(&hbuf, hbs));
  CN(nppiRGBToGray_8u_C3C1R_Ctx(rgb, sRGB, gray, sG, full, ctx));

  struct Op { std::string name; std::function<void()> f; };
  std::vector<Op> ops = {
    {"rgb2gray", [&] { CN(nppiRGBToGray_8u_C3C1R_Ctx(rgb, sRGB, gray, sG, full, ctx)); }},
    {"gauss5x5_rgb", [&] { CN(nppiFilterGauss_8u_C3R_Ctx(rgb + 2 * sRGB + 6, sRGB, out + 2 * sRGB2 + 6, sRGB2,
                                                         inner, NPP_MASK_SIZE_5_X_5, ctx)); }},
    {"resize_half_linear", [&] { CN(nppiResize_8u_C3R_Ctx(rgb, sRGB, full, {0, 0, W, H}, small, sS, {W2, H2},
                                                         {0, 0, W2, H2}, NPPI_INTER_LINEAR, ctx)); }},
    {"sobel_h_gray", [&] { CN(nppiFilterSobelHoriz_8u_C1R_Ctx(gray + sG + 1, sG, g2 + sG2 + 1, sG2, {W - 2, H - 2}, ctx)); }},
    {"histogram256_gray", [&] { CN(nppiHistogramEven_8u_C1R_Ctx(gray, sG, full, hist, 257, 0, 256, hbuf, ctx)); }},
  };
  printf("op,width,height,min_ms,med_ms,Mpix_s,checksum\n");
  cudaEvent_t e0, e1; cudaEventCreate(&e0); cudaEventCreate(&e1);
  std::vector<std::vector<double>> ts(ops.size());
  for (auto &o : ops) { o.f(); o.f(); }
  CK(cudaDeviceSynchronize());
  const int reps = 50;
  for (int r = 0; r < rounds; r++)
    for (size_t k = 0; k < ops.size(); k++) {
      cudaEventRecord(e0);
      for (int i = 0; i < reps; i++) ops[k].f();
      cudaEventRecord(e1); CK(cudaEventSynchronize(e1));
      float ms; cudaEventElapsedTime(&ms, e0, e1); ts[k].push_back(ms / reps);
    }
  // checksums so that the work cannot be optimised away and results can be compared
  std::vector<Npp8u> hg((size_t)W * H); std::vector<Npp32s> hh(256);
  CK(cudaMemcpy2D(hg.data(), W, gray, sG, W, H, cudaMemcpyDeviceToHost));
  CK(cudaMemcpy(hh.data(), hist, 256 * 4, cudaMemcpyDeviceToHost));
  double cs_gray = 0; for (Npp8u c : hg) cs_gray += c;
  long hsum = 0; for (int c : hh) hsum += c;
  for (size_t k = 0; k < ops.size(); k++) {
    std::sort(ts[k].begin(), ts[k].end());
    double chk = k == 0 ? cs_gray / ((double)W * H) : (k == 4 ? (double)hsum : 0);
    printf("%s,%d,%d,%.4f,%.4f,%.0f,%.3f\n", ops[k].name.c_str(), W, H, ts[k][0], ts[k][ts[k].size() / 2],
           (double)W * H / ts[k][0] * 1e-3, chk);
  }
  return 0;
}
