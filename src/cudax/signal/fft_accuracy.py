# fft_accuracy.py : relative L2 error of single-precision FFTs against a double-precision reference.
# GPU: cuFFT through CuPy (pip cuFFT); CPU: NumPy's pocketfft in single precision.
# The input is uniform random complex data in [-0.5, 0.5); the reference is NumPy in double.
import sys, numpy as np, cupy as cp

def relerr(a, ref):
    return float(np.linalg.norm(a - ref) / np.linalg.norm(ref))

print("# cupy", cp.__version__, "cuFFT", cp.cuda.cufft.getVersion(), "numpy", np.__version__)
print("n,cufft_c64,numpy_c64,cufft_roundtrip,cufft_c128")
rng = np.random.default_rng(3)
for n in [1 << 10, 1 << 16, 1 << 20, 1 << 24, 1000, 4099, 6561, 1000003]:
    x = (rng.random(n) - 0.5) + 1j * (rng.random(n) - 0.5)
    ref = np.fft.fft(x)                                   # complex128
    x32 = x.astype(np.complex64)
    g = cp.fft.fft(cp.asarray(x32)).get()
    c = np.fft.fft(x32)                                   # numpy >= 2 keeps complex64
    rt = cp.fft.ifft(cp.fft.fft(cp.asarray(x32))).get()
    g64 = cp.fft.fft(cp.asarray(x)).get()
    print("%d,%.2e,%.2e,%.2e,%.2e" % (n, relerr(g, ref), relerr(c, ref), relerr(rt, x32.astype(np.complex128)),
                                     relerr(g64, ref)), flush=True)
