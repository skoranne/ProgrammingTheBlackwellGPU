// nvjpeg_c.cu : the nvJPEG C API of the CUDA 13.0 toolkit, decoding the synthetic JPEG set with each
// backend (default, hybrid, GPU hybrid, hardware); one image at a time with nvjpegDecode, and the whole
// set with the batched API. Checks the output against the first decoded image of the default backend.
// Build: nvcc -O3 -std=c++17 -arch=sm_121 nvjpeg_c.cu -lnvjpeg -o nvjpeg_c
// Run:   ./nvjpeg_c <dir with *.jpg> [rounds]
#include <nvjpeg.h>
#include <cuda_runtime.h>
#include <cstdio>
#include <cstdlib>
#include <vector>
#include <string>
#include <fstream>
#include <iterator>
#include <algorithm>
#include <chrono>
#include <dirent.h>

static double now_ms() {
  return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

int main(int argc, char **argv) {
  std::string dir = argv[1]; int rounds = argc > 2 ? atoi(argv[2]) : 5;
  std::vector<std::string> names;
  DIR *d = opendir(dir.c_str()); for (dirent *e; (e = readdir(d));) { std::string n = e->d_name; if (n.size() > 4 && n.substr(n.size() - 4) == ".jpg") names.push_back(dir + "/" + n); }
  closedir(d); std::sort(names.begin(), names.end());
  std::vector<std::vector<unsigned char>> files;
  for (auto &n : names) { std::ifstream f(n, std::ios::binary); files.emplace_back(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>()); }
  int W, H, nc; nvjpegChromaSubsampling_t ss; int w[4], h[4];
  { nvjpegHandle_t hh; nvjpegCreateSimple(&hh); nvjpegGetImageInfo(hh, files[0].data(), files[0].size(), &nc, &ss, w, h); W = w[0]; H = h[0]; nvjpegDestroy(hh); }
  int ma, mi; nvjpegGetProperty(MAJOR_VERSION, &ma); nvjpegGetProperty(MINOR_VERSION, &mi);
  printf("# nvJPEG %d.%d, %zu images %dx%d, rounds %d\n", ma, mi, files.size(), W, H, rounds);
  printf("backend,api,status,min_ms,med_ms,images_s,Mpix_s,maxdiff\n");
  size_t n = files.size();
  std::vector<nvjpegImage_t> out(n);
  for (auto &o : out) { o = {}; for (int c = 0; c < 3; c++) { cudaMalloc(&o.channel[c], (size_t)W * H); o.pitch[c] = W; } }
  std::vector<unsigned char> ref((size_t)W * H), cur((size_t)W * H);
  bool have_ref = false;
  struct B { const char *name; nvjpegBackend_t b; } bs[] = {{"default", NVJPEG_BACKEND_DEFAULT}, {"hybrid", NVJPEG_BACKEND_HYBRID},
    {"gpu_hybrid", NVJPEG_BACKEND_GPU_HYBRID}, {"hardware", NVJPEG_BACKEND_HARDWARE}};
  cudaStream_t st; cudaStreamCreate(&st);
  for (B b : bs) {
    nvjpegHandle_t h; nvjpegJpegState_t js;
    nvjpegStatus_t s = nvjpegCreateEx(b.b, nullptr, nullptr, 0, &h);
    if (s != NVJPEG_STATUS_SUCCESS) { printf("%s,create,error %d\n", b.name, (int)s); continue; }
    nvjpegJpegStateCreate(h, &js);
    for (int api = 0; api < 2; api++) {
      auto run = [&]() -> nvjpegStatus_t {
        if (api == 0) {
          for (size_t i = 0; i < n; i++) {
            nvjpegStatus_t r = nvjpegDecode(h, js, files[i].data(), files[i].size(), NVJPEG_OUTPUT_RGB, &out[i], st);
            if (r != NVJPEG_STATUS_SUCCESS) return r;
          }
        } else {
          std::vector<const unsigned char *> p(n); std::vector<size_t> l(n);
          for (size_t i = 0; i < n; i++) { p[i] = files[i].data(); l[i] = files[i].size(); }
          nvjpegStatus_t r = nvjpegDecodeBatchedInitialize(h, js, (int)n, 1, NVJPEG_OUTPUT_RGB);
          if (r != NVJPEG_STATUS_SUCCESS) return r;
          r = nvjpegDecodeBatched(h, js, p.data(), l.data(), out.data(), st);
          if (r != NVJPEG_STATUS_SUCCESS) return r;
        }
        return cudaStreamSynchronize(st) == cudaSuccess ? NVJPEG_STATUS_SUCCESS : NVJPEG_STATUS_EXECUTION_FAILED;
      };
      const char *an = api == 0 ? "single" : "batched";
      for (auto &o : out) cudaMemset(o.channel[0], 0, (size_t)W * H);
      nvjpegStatus_t r = run();
      if (r != NVJPEG_STATUS_SUCCESS) { printf("%s,%s,error %d\n", b.name, an, (int)r); continue; }
      cudaMemcpy(cur.data(), out[0].channel[0], (size_t)W * H, cudaMemcpyDeviceToHost);
      if (!have_ref) { ref = cur; have_ref = true; }
      int md = 0; for (size_t i = 0; i < cur.size(); i++) md = std::max(md, abs((int)cur[i] - (int)ref[i]));
      std::vector<double> ts;
      for (int k = 0; k < rounds; k++) { double a = now_ms(); run(); ts.push_back(now_ms() - a); }
      std::sort(ts.begin(), ts.end());
      printf("%s,%s,ok,%.2f,%.2f,%.1f,%.0f,%d\n", b.name, an, ts[0], ts[ts.size() / 2], n / ts[0] * 1e3,
             (double)n * W * H / ts[0] * 1e-3, md);
      fflush(stdout);
    }
    nvjpegJpegStateDestroy(js); nvjpegDestroy(h);
  }
  return 0;
}
