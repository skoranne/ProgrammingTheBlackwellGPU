// px11_threads.cu : host threads and streams.  T OpenMP threads each launch
// L small kernels on a stream of their own ("mt"), against one thread that
// launches the same T*L kernels round-robin on the same T streams ("st").
// Build : nvcc -O3 -arch=sm_121 -Xcompiler -fopenmp px11_threads.cu -o px11_threads -lgomp
// Run   : ./px11_threads [L]
#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <omp.h>
#include <vector>
#include <cuda_runtime.h>

__global__ void tick(int *counter) {
  if (threadIdx.x == 0) counter[0] += 1;  // one block: no race within a stream
}

static double now() {
  using namespace std::chrono;
  return duration<double>(steady_clock::now().time_since_epoch()).count();
}

int main(int argc, char **argv) {
  const int L = argc > 1 ? atoi(argv[1]) : 20000;
  const int Ts[] = {1, 2, 4, 10, 20};
  const int maxT = 20;
  int *cnt = nullptr;
  cudaMalloc(&cnt, maxT * 64 * sizeof(int));  // one counter per stream, 256 bytes apart
  std::vector<cudaStream_t> st(maxT);
  for (auto &s : st)
    if (cudaStreamCreate(&s) != cudaSuccess) return 2;
  tick<<<1, 32>>>(cnt);  // first launch: load the module
  cudaDeviceSynchronize();
  printf("# L=%d launches per stream; times are best of 5\n", L);
  printf("# mode T  submit_s  total_s  launches_per_s  us_per_launch(submit)  counters_ok\n");
  for (int T : Ts) {
    for (int mode = 0; mode < 2; mode++) {  // 0 = one host thread, 1 = T host threads
      double bsub = 1e300, btot = 1e300;
      bool ok = true;
      for (int rep = 0; rep < 5; rep++) {
        cudaMemset(cnt, 0, maxT * 64 * sizeof(int));
        cudaDeviceSynchronize();
        double t0 = now(), tsub;
        if (mode == 0) {
          for (int i = 0; i < L; i++)
            for (int t = 0; t < T; t++) tick<<<1, 32, 0, st[t]>>>(cnt + 64 * t);
          tsub = now() - t0;
        } else {
#pragma omp parallel num_threads(T)
          {
            int t = omp_get_thread_num();
            for (int i = 0; i < L; i++) tick<<<1, 32, 0, st[t]>>>(cnt + 64 * t);
          }
          tsub = now() - t0;
        }
        cudaError_t es = cudaDeviceSynchronize();
        double ttot = now() - t0;
        cudaError_t el = cudaGetLastError();
        if (es != cudaSuccess || el != cudaSuccess) {
          printf("CUDA error: sync '%s', last '%s'\n", cudaGetErrorString(es), cudaGetErrorString(el));
          return 2;
        }
        if (ttot < btot) { btot = ttot; bsub = tsub; }
        std::vector<int> h(maxT * 64);
        cudaMemcpy(h.data(), cnt, h.size() * sizeof(int), cudaMemcpyDeviceToHost);
        for (int t = 0; t < T; t++) ok = ok && (h[64 * t] == L);
      }
      printf("%s %2d  %.6f  %.6f  %10.0f  %6.2f  %s\n", mode ? "mt" : "st", T, bsub, btot,
             (double)T * L / btot, bsub / ((double)T * L) * 1e6, ok ? "yes" : "NO");
    }
  }
  return 0;
}
