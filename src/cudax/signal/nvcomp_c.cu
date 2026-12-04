// nvcomp_c.cu : nvCOMP 5.2 low-level batched C API on the GB10: every codec on the data sets of
// nvcomp_bench.py (dumped as raw files by `python nvcomp_bench.py dump`), 64 KiB chunks, data and
// chunk tables resident on the device, CUDA-event timing of compression and decompression.
// Build: nvcc -O3 -std=c++17 -arch=sm_121 -I$NVCOMP_ROOT/include nvcomp_c.cu -L$NVCOMP_ROOT/lib -lnvcomp -o nvcomp_c
// Run:   ./nvcomp_c data/raw 5
#include <nvcomp/lz4.h>
#include <nvcomp/snappy.h>
#include <nvcomp/zstd.h>
#include <nvcomp/gdeflate.h>
#include <nvcomp/deflate.h>
#include <nvcomp/ans.h>
#include <nvcomp/bitcomp.h>
#include <nvcomp/cascaded.h>
#include <nvcomp.h>
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <fstream>
#include <iterator>
#include <algorithm>

#define CK(x) do { cudaError_t e = (x); if (e != cudaSuccess) { \
  fprintf(stderr, "CUDA %s at %d\n", cudaGetErrorString(e), __LINE__); exit(1);} } while (0)

static const size_t CH = 65536;

struct Result { double ratio, comp_ms, dec_ms; bool ok; int st; };

// One function per codec, generated from the common shape of the batched API.
#define CODEC(NAME, ALG)                                                                           \
Result run_##NAME(const unsigned char *din, size_t n, nvcompBatched##ALG##CompressOpts_t co, int rounds) { \
  nvcompBatched##ALG##DecompressOpts_t dop = nvcompBatched##ALG##DecompressDefaultOpts;           \
  size_t nch = (n + CH - 1) / CH, tmp_c, tmp_d, maxout;                                          \
  nvcompBatched##ALG##CompressGetTempSizeAsync(nch, CH, co, &tmp_c, n);                          \
  nvcompBatched##ALG##CompressGetMaxOutputChunkSize(CH, co, &maxout);                            \
  nvcompBatched##ALG##DecompressGetTempSizeAsync(nch, CH, dop, &tmp_d, n);                       \
  maxout = (maxout + 7) / 8 * 8;                                                                  \
  void *tc, *td; unsigned char *cbuf, *dbuf;                                                      \
  CK(cudaMalloc(&tc, tmp_c + 8)); CK(cudaMalloc(&td, tmp_d + 8));                                  \
  CK(cudaMalloc(&cbuf, nch * maxout)); CK(cudaMalloc(&dbuf, n));                                   \
  std::vector<void *> hin(nch), hc(nch), hd(nch); std::vector<size_t> hsz(nch);                   \
  for (size_t i = 0; i < nch; i++) { hin[i] = (void *)(din + i * CH); hc[i] = cbuf + i * maxout;  \
    hd[i] = dbuf + i * CH; hsz[i] = std::min(CH, n - i * CH); }                                   \
  void **pin, **pc, **pd; size_t *psz, *pcsz, *pact; nvcompStatus_t *stat;                        \
  CK(cudaMalloc(&pin, nch * 8)); CK(cudaMalloc(&pc, nch * 8)); CK(cudaMalloc(&pd, nch * 8));       \
  CK(cudaMalloc(&psz, nch * 8)); CK(cudaMalloc(&pcsz, nch * 8)); CK(cudaMalloc(&pact, nch * 8));   \
  CK(cudaMalloc(&stat, nch * sizeof(nvcompStatus_t)));                                            \
  cudaMemcpy(pin, hin.data(), nch * 8, cudaMemcpyHostToDevice);                                   \
  cudaMemcpy(pc, hc.data(), nch * 8, cudaMemcpyHostToDevice);                                     \
  cudaMemcpy(pd, hd.data(), nch * 8, cudaMemcpyHostToDevice);                                     \
  cudaMemcpy(psz, hsz.data(), nch * 8, cudaMemcpyHostToDevice);                                   \
  auto comp = [&]() { return nvcompBatched##ALG##CompressAsync((const void *const *)pin, psz, CH, nch, tc, tmp_c, \
                                                              pc, pcsz, co, stat, 0); };          \
  auto dec = [&]() { return nvcompBatched##ALG##DecompressAsync((const void *const *)pc, pcsz, psz, pact, nch, td, tmp_d, \
                                                               pd, dop, stat, 0); };              \
  Result r{0, 1e30, 1e30, false, 0};                                                              \
  nvcompStatus_t s1 = comp(); CK(cudaDeviceSynchronize());                                        \
  nvcompStatus_t s2 = dec(); CK(cudaDeviceSynchronize());                                         \
  r.st = (int)s1 * 100 + (int)s2;                                                                 \
  std::vector<size_t> hcs(nch); cudaMemcpy(hcs.data(), pcsz, nch * 8, cudaMemcpyDeviceToHost);    \
  size_t tot = 0; for (size_t v : hcs) tot += v; r.ratio = (double)n / tot;                       \
  std::vector<unsigned char> a(n), b(n); cudaMemcpy(a.data(), din, n, cudaMemcpyDeviceToHost);    \
  cudaMemcpy(b.data(), dbuf, n, cudaMemcpyDeviceToHost); r.ok = s1 == 0 && s2 == 0 && a == b;     \
  cudaEvent_t e0, e1, e2; cudaEventCreate(&e0); cudaEventCreate(&e1); cudaEventCreate(&e2);       \
  for (int k = 0; k < rounds; k++) {                                                              \
    cudaEventRecord(e0); comp(); cudaEventRecord(e1); dec(); cudaEventRecord(e2);                 \
    CK(cudaEventSynchronize(e2)); float x, y; cudaEventElapsedTime(&x, e0, e1);                   \
    cudaEventElapsedTime(&y, e1, e2); r.comp_ms = std::min(r.comp_ms, (double)x);                 \
    r.dec_ms = std::min(r.dec_ms, (double)y); }                                                   \
  cudaFree(tc); cudaFree(td); cudaFree(cbuf); cudaFree(dbuf); cudaFree(pin); cudaFree(pc);        \
  cudaFree(pd); cudaFree(psz); cudaFree(pcsz); cudaFree(pact); cudaFree(stat);                    \
  return r; }

CODEC(lz4, LZ4)
CODEC(snappy, Snappy)
CODEC(zstd, Zstd)
CODEC(gdeflate, Gdeflate)
CODEC(deflate, Deflate)
CODEC(ans, ANS)
CODEC(bitcomp, Bitcomp)
CODEC(cascaded, Cascaded)

int main(int argc, char **argv) {
  std::string dir = argc > 1 ? argv[1] : "data/raw"; int rounds = argc > 2 ? atoi(argv[2]) : 5;
  printf("# nvCOMP %d.%d.%d batched C API, chunk %zu, rounds %d\n", NVCOMP_VER_MAJOR, NVCOMP_VER_MINOR,
         NVCOMP_VER_PATCH, CH, rounds);
  printf("mode,data,codec,ratio,comp_GBs,decomp_GBs,check\n");
  const char *sets[] = {"text", "int32_sorted", "float32_sensor", "float32_sparse", "random"};
  for (const char *s : sets) {
    std::ifstream f(dir + "/" + s + ".bin", std::ios::binary);
    std::vector<unsigned char> h((std::istreambuf_iterator<char>(f)), std::istreambuf_iterator<char>());
    size_t n = h.size(); unsigned char *din; CK(cudaMalloc(&din, n));
    CK(cudaMemcpy(din, h.data(), n, cudaMemcpyHostToDevice));
    bool typed4 = std::string(s) != "text" && std::string(s) != "random";
    nvcompType_t t4 = std::string(s) == "int32_sorted" ? NVCOMP_TYPE_INT : NVCOMP_TYPE_UINT;
    auto pr = [&](const char *name, Result r) {
      printf("gpuC,%s,%s,%.3f,%.2f,%.2f,%s\n", s, name, r.ratio, n / r.comp_ms * 1e-6, n / r.dec_ms * 1e-6,
             r.ok ? "ok" : ("FAIL st=" + std::to_string(r.st)).c_str());
      fflush(stdout);
    };
    pr("LZ4", run_lz4(din, n, nvcompBatchedLZ4CompressDefaultOpts, rounds));
    pr("Snappy", run_snappy(din, n, nvcompBatchedSnappyCompressDefaultOpts, rounds));
    pr("Deflate", run_deflate(din, n, nvcompBatchedDeflateCompressDefaultOpts, rounds));
    pr("GDeflate", run_gdeflate(din, n, nvcompBatchedGdeflateCompressDefaultOpts, rounds));
    { auto o = nvcompBatchedGdeflateCompressDefaultOpts; o.algorithm = 4; pr("GDeflate-hi", run_gdeflate(din, n, o, rounds)); }
    pr("Zstd", run_zstd(din, n, nvcompBatchedZstdCompressDefaultOpts, rounds));
    pr("ANS", run_ans(din, n, nvcompBatchedANSCompressDefaultOpts, rounds));
    { auto o = nvcompBatchedBitcompCompressDefaultOpts; if (typed4) o.data_type = t4; pr("Bitcomp", run_bitcomp(din, n, o, rounds)); }
    { auto o = nvcompBatchedCascadedCompressDefaultOpts; o.type = typed4 ? t4 : NVCOMP_TYPE_UCHAR; pr("Cascaded", run_cascaded(din, n, o, rounds)); }
    cudaFree(din);
  }
  return 0;
}
