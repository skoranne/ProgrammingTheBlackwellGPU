// bw02_clc_probe.cu : compile-only probe of the Cluster Launch Control instructions
// (unicast and multicast try_cancel, query_cancel) for several targets.
#include <cstdint>
__global__ void __cluster_dims__(2, 1, 1) probe(int *out) {
  __shared__ alignas(16) uint64_t resp[2];
  __shared__ alignas(8) uint64_t bar;
  uint32_t r = (uint32_t)__cvta_generic_to_shared(resp), b = (uint32_t)__cvta_generic_to_shared(&bar);
  if (threadIdx.x == 0) {
    asm volatile("mbarrier.init.shared::cta.b64 [%0], 1;" ::"r"(b));
    asm volatile("clusterlaunchcontrol.try_cancel.async.shared::cta.mbarrier::complete_tx::bytes.b128 [%0], [%1];" ::"r"(r), "r"(b) : "memory");
#ifdef MULTICAST
    asm volatile("clusterlaunchcontrol.try_cancel.async.shared::cta.mbarrier::complete_tx::bytes.multicast::cluster::all.b128 [%0], [%1];" ::"r"(r), "r"(b) : "memory");
#endif
    uint32_t ok, x;
    asm volatile("{ .reg .b128 q; .reg .b64 lo, hi; .reg .pred p; ld.shared.v2.b64 {lo, hi}, [%2]; mov.b128 q, {lo, hi};"
                 " clusterlaunchcontrol.query_cancel.is_canceled.pred.b128 p, q; selp.u32 %0, 1, 0, p;"
                 " clusterlaunchcontrol.query_cancel.get_first_ctaid::x.b32.b128 %1, q; }"
                 : "=r"(ok), "=r"(x) : "r"(r) : "memory");
    out[0] = ok + x;
  }
}
