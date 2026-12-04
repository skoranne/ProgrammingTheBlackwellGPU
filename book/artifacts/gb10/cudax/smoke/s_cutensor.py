# cuTENSOR through nvmath.tensor (CuPy 14 no longer ships the cupyx.cutensor binding)
import cupy as cp, ctypes, os, cutensor, nvmath
a = cp.random.rand(8, 16, 32, dtype=cp.float32); b = cp.random.rand(32, 16, 4, dtype=cp.float32)
c = nvmath.tensor.binary_contraction("ijk,kjl->il", a, b)
ok = float(cp.abs(c - cp.einsum('ijk,kjl->il', a, b)).max()) < 1e-3
L = ctypes.CDLL(os.path.join(list(cutensor.__path__)[0], "lib", "libcutensor.so.2")); L.cutensorGetVersion.restype = ctypes.c_size_t
print("cuTENSOR", "PASS" if ok else "FAIL", L.cutensorGetVersion(), "nvmath.tensor.binary_contraction ijk,kjl->il")
