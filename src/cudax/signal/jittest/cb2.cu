// sar_cb.cu : cuFFT LTO store callback for SAR range compression.
// The forward FFT of each range line stores X[k] * F[k], where F = conj(H)/N is the
// precomputed, normalised conjugate spectrum of the chirp (passed in callerInfo).
// Build: nvcc -arch=sm_121 -dc -dlto -fatbin sar_cb.cu -o sar_cb.fatbin
#include <cufftXt.h>

struct CbInfo { const cufftComplex *filt; unsigned long long n; };

__device__ void sar_store_cb(void *dataOut, unsigned long long offset,
                                        cufftComplex x, void *callerInfo, void *) {
  const CbInfo *ci = (const CbInfo *)callerInfo;
  cufftComplex f = ci->filt[offset % ci->n];          // same filter for every line
  cufftComplex y = {x.x * f.x - x.y * f.y, x.x * f.y + x.y * f.x};
  ((cufftComplex *)dataOut)[offset] = y;
}
