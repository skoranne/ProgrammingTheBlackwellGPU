# MathDx device API: cuFFTDx 64-point FFT executed per thread inside a numba-cuda kernel (nvmath.device.FFT)
import numpy as np, nvmath
from numba import cuda
from nvmath.device import FFT
# Workaround (nvmath-python 1.0.1): the kernel's code type is auto-detected as "12.1a" on GB10, which compares greater
# than MAX_SUPPORTED_CC = 12.1 and is rejected by check_sm. Allow the arch-specific variant of the same CC.
import nvmath.device.common as _c, nvmath.device.common_cuda as _cc
_c.MAX_SUPPORTED_CC = _cc.ComputeCapability(_c.MAX_SUPPORTED_CC.major, _c.MAX_SUPPORTED_CC.minor, "a")
fft = FFT(size=64, precision=np.float32, fft_type="c2c", execution="Thread", direction="forward", sm=121)  # auto-detect gives "12.1a" and is rejected
SZ, VT = fft.storage_size, fft.value_type
@cuda.jit
def k(data):
    t = cuda.local.array(SZ, dtype=VT)
    for i in range(64): t[i] = data[cuda.threadIdx.x, i]
    fft.execute(t)
    for i in range(64): data[cuda.threadIdx.x, i] = t[i]
x = (np.random.rand(4, 64) + 1j*np.random.rand(4, 64)).astype(np.complex64); d = cuda.to_device(x); k[1, 4](d); y = d.copy_to_host()
err = np.abs(y - np.fft.fft(x, axis=-1)).max()
print("MathDx/cuFFTDx", "PASS" if err < 1e-3 else "FAIL", nvmath.__version__, "64-pt thread FFT in numba-cuda kernel, max err %.2e" % err)
