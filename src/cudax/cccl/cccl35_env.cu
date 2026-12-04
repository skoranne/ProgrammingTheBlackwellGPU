// cccl35_env.cu : what CCCL 3.5 (headers of the pip wheel nvidia-cuda-cccl 13.3.5) adds over the
// CCCL 3.0.1 of the CUDA 13.0 toolkit: owning cuda::stream, cuda::device_memory_pool, cuda::buffer,
// and the single-call CUB API that takes an execution environment instead of temp storage.
//   cccl35_env [rounds]  : per-call cost of many small reductions, two-phase vs environment API
#include "cccl_common.h"

#include <cub/device/device_reduce.cuh>
#include <cuda/buffer>
#include <cuda/devices>
#include <cuda/memory_pool>
#include <cuda/std/execution>
#include <cuda/stream>

int main(int argc, char **argv) {
  int rounds = argc > 1 ? atoi(argv[1]) : 7;
  const int K = 2000;
  printf("# CCCL %d.%d.%d\n", CCCL_MAJOR_VERSION, CCCL_MINOR_VERSION, CCCL_PATCH_VERSION);
  cuda::stream st{cuda::devices[0]};              // owning stream, destroyed at scope exit
  cuda::device_memory_pool pool{cuda::devices[0]};  // owning stream-ordered pool (cudaMemPool_t)
  for (int lg : {10, 14, 18}) {
    size_t n = (size_t)1 << lg;
    std::vector<float> h(n);
    double ref = 0;
    for (size_t i = 0; i < n; i++) h[i] = (float)(mix64(i) & 0xff), ref += h[i];
    // buffers allocated from the pool on the stream, filled from host iterators
    auto in = cuda::make_buffer<float>(st, pool.as_ref(), h.begin(), h.end());
    auto out = cuda::make_buffer<float>(st, pool.as_ref(), 1, 0.0f);
    float *pin = in.data(), *pout = out.data();
    size_t tb = 0;
    CK(cub::DeviceReduce::Sum(nullptr, tb, pin, pout, n, st.get()));
    void *tmp;
    CK(cudaMalloc(&tmp, tb));
    // environments: the stream alone (CUB then allocates temp storage from its default resource),
    // and the stream together with our pool as memory resource
    auto env_pool = cuda::std::execution::env{cuda::stream_ref{st}, cuda::mr::resource_ref<cuda::mr::device_accessible>{pool.as_ref()}};
    const char *names[] = {"two_phase_prealloc", "env_stream", "env_stream_pool"};
    std::vector<std::vector<double>> t(3);
    int ok[3] = {1, 1, 1};
    for (int r = 0; r < rounds + 1; r++) {
      for (int v = 0; v < 3; v++) {
        st.sync();
        double t0 = now_s();
        for (int k = 0; k < K; k++) {
          if (v == 0) CK(cub::DeviceReduce::Sum(tmp, tb, pin, pout, n, st.get()));
          if (v == 1) CK(cub::DeviceReduce::Sum(pin, pout, n, cuda::stream_ref{st}));
          if (v == 2) CK(cub::DeviceReduce::Sum(pin, pout, n, env_pool));
        }
        st.sync();
        double dt = now_s() - t0;
        float g = 0;
        CK(cudaMemcpy(&g, pout, 4, cudaMemcpyDeviceToHost));
        ok[v] &= g == (float)ref;
        if (r) t[v].push_back(dt / K);
      }
    }
    for (int v = 0; v < 3; v++) {
      double mn, md;
      minmed(t[v], mn, md);
      printf("RESULT op=small35 impl=%s lg=%d n=%zu calls=%d min_us=%.3f med_us=%.3f ok=%d\n", names[v], lg, n, K,
             mn * 1e6, md * 1e6, ok[v]);
    }
    CK(cudaFree(tmp));
  }
  return 0;
}
