// sar_cb.cu : cuFFT LTO store callback for SAR range compression.
// The forward FFT of each range line stores X[k] * F[k], where F = conj(H)/N is the
// precomputed, normalised conjugate spectrum of the chirp (passed in callerInfo).
// Build: nvcc -gencode=arch=compute_121,code=lto_121 -dc -fatbin sar_cb.cu -o sar_cb.fatbin
// Pitfalls met on the GB10: the plan fails with the system cuFFT 12.0 (CUFFT_INTERNAL_ERROR in
// cufftMakePlanMany); it works with the cuFFT 12.5 + nvJitLink 13.5 of the pip wheels, and only if the
// callback is NOT declared extern "C" (then nvJitLink fails, CUFFT_NVJITLINK_FAILURE). The symbol name
// given to cufftXtSetJITCallback is the plain name, "sar_store_cb".
#include <cufftXt.h>

struct CbInfo { const cufftComplex *filt; unsigned long long n; };

__device__ void sar_store_cb(void *dataOut, unsigned long long offset,
                             cufftComplex x, void *callerInfo, void *) {
  const CbInfo *ci = (const CbInfo *)callerInfo;
  cufftComplex f = ci->filt[offset % ci->n];          // same filter for every line
  cufftComplex y = {x.x * f.x - x.y * f.y, x.x * f.y + x.y * f.x};
  ((cufftComplex *)dataOut)[offset] = y;
}
