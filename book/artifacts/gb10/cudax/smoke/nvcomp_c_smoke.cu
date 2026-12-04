// nvCOMP 5.2 C API (tarball ~/opt/nvcomp-5.2): LZ4 batched compress + decompress of one 64 KiB chunk
#include <cstdio>
#include <vector>
#include <cuda_runtime.h>
#include <nvcomp/lz4.h>
#include <nvcomp.h>
int main() {
  const size_t n = 65536; std::vector<unsigned char> h(n); for (size_t i = 0; i < n; i++) h[i] = (i / 64) & 0xff;
  void *din; cudaMalloc(&din, n); cudaMemcpy(din, h.data(), n, cudaMemcpyHostToDevice);
  nvcompBatchedLZ4CompressOpts_t co = nvcompBatchedLZ4CompressDefaultOpts; nvcompBatchedLZ4DecompressOpts_t dop = nvcompBatchedLZ4DecompressDefaultOpts;
  size_t tmp, maxout; nvcompBatchedLZ4CompressGetTempSizeAsync(1, n, co, &tmp, n); nvcompBatchedLZ4CompressGetMaxOutputChunkSize(n, co, &maxout);
  void *dtmp, *dout; cudaMalloc(&dtmp, tmp + 1); cudaMalloc(&dout, maxout);
  void **pin, **pout; size_t *psz, *pcsz; cudaMallocManaged(&pin, 8); cudaMallocManaged(&pout, 8); cudaMallocManaged(&psz, 8); cudaMallocManaged(&pcsz, 8);
  pin[0] = din; pout[0] = dout; psz[0] = n; nvcompStatus_t *stat; cudaMallocManaged(&stat, sizeof(nvcompStatus_t));
  nvcompStatus_t s1 = nvcompBatchedLZ4CompressAsync((const void* const*)pin, psz, n, 1, dtmp, tmp, pout, pcsz, co, stat, 0); cudaDeviceSynchronize(); size_t csz = pcsz[0];
  void *dres; cudaMalloc(&dres, n); size_t dtmpsz; nvcompBatchedLZ4DecompressGetTempSizeAsync(1, n, dop, &dtmpsz, n); void *dt2; cudaMalloc(&dt2, dtmpsz + 1);
  void **pres; size_t *pact; cudaMallocManaged(&pres, 8); cudaMallocManaged(&pact, 8); pres[0] = dres;
  nvcompStatus_t s2 = nvcompBatchedLZ4DecompressAsync((const void* const*)pout, pcsz, psz, pact, 1, dt2, dtmpsz, pres, dop, stat, 0); cudaDeviceSynchronize();
  std::vector<unsigned char> r(n); cudaMemcpy(r.data(), dres, n, cudaMemcpyDeviceToHost); bool ok = s1 == 0 && s2 == 0 && r == h;
  printf("nvCOMP(C) %s v%d.%d.%d LZ4 64 KiB -> %zu B -> roundtrip\n", ok ? "PASS" : "FAIL", NVCOMP_VER_MAJOR, NVCOMP_VER_MINOR, NVCOMP_VER_PATCH, csz); return 0;
}
