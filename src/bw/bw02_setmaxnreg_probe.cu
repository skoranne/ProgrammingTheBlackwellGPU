// bw02_setmaxnreg_probe.cu : does setmaxnreg survive ptxas for a target?
// The kernel fixes its register count at entry with __maxnreg__ (needed by ptxas).
#include <cstdint>
__global__ void __maxnreg__(168) ws(float *out) {
  int wg = threadIdx.x / 128;
  if (wg == 0) asm volatile("setmaxnreg.dec.sync.aligned.u32 40;");    // producer warpgroup
  else         asm volatile("setmaxnreg.inc.sync.aligned.u32 232;");   // consumer warpgroups
  out[threadIdx.x] = (float)wg;
}
