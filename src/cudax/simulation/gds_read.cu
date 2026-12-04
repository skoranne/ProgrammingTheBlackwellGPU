// gds_read.cu : reading a file into GPU-usable memory on the GB10, cuFile (GPUDirect Storage, here in
// compatibility mode) against POSIX reads.  The file holds uint32 i at word i; every read is verified
// on the GPU (untimed).  Variants, each reading the whole file in CHUNK pieces:
//   cufile_dev      : cuFileRead into cudaMalloc memory (buffer registered), file opened O_DIRECT
//   posix_um_1t     : pread, O_DIRECT, one thread, into cudaMallocManaged memory (CPU and GPU share it)
//   posix_um_4t     : the same with 4 threads (cuFile uses 4 I/O threads by default)
//   posix_pin_copy  : pread O_DIRECT, 4 threads, into pinned host memory, then cudaMemcpy to cudaMalloc memory
//   posix_um_cached : pread without O_DIRECT, 4 threads, into managed memory (page cache warm)
// Usage: gds_read <file> <GiB> [rounds].  Build: nvcc -O2 -arch=sm_121 gds_read.cu -lcufile -o gds_read
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <string>
#include <thread>
#include <unistd.h>
#include <vector>
#include <cuda_runtime.h>
#include <cufile.h>

static const size_t CHUNK = 16u << 20;
static double now() { return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count(); }

__global__ void check(const unsigned *p, size_t n, unsigned long long *bad) {
  size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x, st = (size_t)gridDim.x * blockDim.x;
  unsigned long long b = 0;
  for (; i < n; i += st) b += (p[i] != (unsigned)i);
  if (b) atomicAdd(bad, b);
}
static unsigned long long verify(const void *p, size_t bytes) {
  unsigned long long *d, h = 0;
  cudaMallocManaged(&d, 8); *d = 0;
  check<<<1024, 256>>>((const unsigned *)p, bytes / 4, d); cudaDeviceSynchronize();
  h = *d; cudaFree(d); return h;
}

static void make_file(const char *fn, size_t bytes) {
  int fd = open(fn, O_CREAT | O_WRONLY | O_TRUNC, 0644);
  std::vector<unsigned> buf(CHUNK / 4);
  for (size_t off = 0; off < bytes; off += CHUNK) {
    for (size_t k = 0; k < buf.size(); k++) buf[k] = (unsigned)(off / 4 + k);
    if (write(fd, buf.data(), CHUNK) != (ssize_t)CHUNK) { perror("write"); exit(1); }
  }
  fsync(fd); close(fd);
}

static void posix_read(int fd, char *dst, size_t bytes, int nt) {
  std::vector<std::thread> th;
  for (int t = 0; t < nt; t++)
    th.emplace_back([=] {
      for (size_t off = (size_t)t * CHUNK; off < bytes; off += (size_t)nt * CHUNK)
        if (pread(fd, dst + off, CHUNK, off) != (ssize_t)CHUNK) { perror("pread"); exit(1); }
    });
  for (auto &x : th) x.join();
}

int main(int argc, char **argv) {
  setvbuf(stdout, NULL, _IOLBF, 0);
  const char *fn = argv[1];
  size_t bytes = (size_t)atoi(argv[2]) << 30;
  int rounds = argc > 3 ? atoi(argv[3]) : 5;
  if (access(fn, R_OK) != 0) { printf("# writing %s\n", fn); make_file(fn, bytes); }
  cudaFree(0);
  double t = now();
  CUfileError_t st = cuFileDriverOpen();
  printf("# cuFileDriverOpen status %d (%.3f s)\n", st.err, now() - t);
  void *dbuf, *um, *pin;
  cudaMalloc(&dbuf, bytes); cudaMallocManaged(&um, bytes); cudaMallocHost(&pin, bytes);
  memset(um, 0, bytes); memset(pin, 0, bytes);   // first-touch outside the timed region
  t = now();
  st = cuFileBufRegister(dbuf, bytes, 0);
  printf("# cuFileBufRegister %d (%.3f s)\n", st.err, now() - t);
  const char *names[] = {"cufile_dev", "posix_um_1t", "posix_um_4t", "posix_pin_copy", "posix_um_cached"};
  std::vector<std::vector<double>> ts(5);
  for (int r = 0; r < rounds; r++)
    for (int v = 0; v < 5; v++) {
      cudaMemset(dbuf, 0, bytes); memset(um, 0, bytes); cudaDeviceSynchronize();
      int fd = open(fn, v == 4 ? O_RDONLY : (O_RDONLY | O_DIRECT));
      if (v == 4) posix_read(fd, (char *)um, bytes, 4);   // warm the page cache for this variant
      const void *res = um;
      double t0 = now();
      if (v == 0) {
        CUfileDescr_t de; memset(&de, 0, sizeof de);
        de.handle.fd = fd; de.type = CU_FILE_HANDLE_TYPE_OPAQUE_FD;
        CUfileHandle_t fh; cuFileHandleRegister(&fh, &de);
        for (size_t off = 0; off < bytes; off += CHUNK)
          if (cuFileRead(fh, dbuf, CHUNK, off, off) != (ssize_t)CHUNK) { printf("cuFileRead failed\n"); return 1; }
        cuFileHandleDeregister(fh);
        res = dbuf;
      } else if (v == 1) posix_read(fd, (char *)um, bytes, 1);
      else if (v == 2 || v == 4) posix_read(fd, (char *)um, bytes, 4);
      else { posix_read(fd, (char *)pin, bytes, 4); cudaMemcpy(dbuf, pin, bytes, cudaMemcpyHostToDevice); res = dbuf; }
      double dt = now() - t0;
      close(fd);
      unsigned long long bad = verify(res, bytes);
      ts[v].push_back(dt);
      printf("round %d %s %.4f s %.3f GB/s bad_words %llu\n", r, names[v], dt, bytes / dt / 1e9, bad);
      fflush(stdout);
    }
  printf("# variant GiB min_s GB_per_s_at_min median_s\n");
  for (int v = 0; v < 5; v++) {
    auto x = ts[v]; std::sort(x.begin(), x.end());
    printf("summary %s %zu %.4f %.3f %.4f\n", names[v], bytes >> 30, x[0], bytes / x[0] / 1e9, x[x.size() / 2]);
  }
  cuFileBufDeregister(dbuf); cuFileDriverClose();
  return 0;
}
