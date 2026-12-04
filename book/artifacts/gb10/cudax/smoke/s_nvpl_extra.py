# NVPL Sparse / Tensor / ScaLAPACK: load the libraries and create handles (BLAS/LAPACK/FFT/RAND are in nvpl_smoke.c)
import ctypes, os, nvpl
L = os.path.join(nvpl.__path__[0], "lib")
sp = ctypes.CDLL(os.path.join(L, "libnvpl_sparse.so.0")); h = ctypes.c_void_p(); s1 = sp.nvpl_sparse_create(ctypes.byref(h)); v = ctypes.c_int(); sp.nvpl_sparse_get_version(h, ctypes.byref(v))
print("NVPL-Sparse", "PASS" if s1 == 0 else "FAIL", v.value, "handle create")
tn = ctypes.CDLL(os.path.join(L, "libnvpl_tensor.so.0")); tn.nvpltensorGetVersion.restype = ctypes.c_size_t; th = ctypes.c_void_p(); s2 = tn.nvpltensorCreate(ctypes.byref(th))
print("NVPL-Tensor", "PASS" if s2 == 0 else "FAIL", tn.nvpltensorGetVersion(), "handle create")
for lib in ("libnvpl_scalapack_lp64.so.0",):
    try: ctypes.CDLL(os.path.join(L, "libnvpl_blacs_lp64_openmpi5.so.0"), mode=ctypes.RTLD_GLOBAL); ctypes.CDLL(os.path.join(L, lib)); print("NVPL-ScaLAPACK", "PASS", "-", "dlopen (needs MPI to run)")
    except OSError as e: print("NVPL-ScaLAPACK", "LOAD-ONLY-FAIL", "-", str(e)[:100])
