import ctypes, os, nvidia
p = os.path.join(nvidia.__path__[0], "cu13", "lib", "libcusparseLt.so.0")
L = ctypes.CDLL(p); h = ctypes.create_string_buffer(1024); st = L.cusparseLtInit(h); v = ctypes.c_int(); L.cusparseLtGetVersion(h, ctypes.byref(v))
print("cuSPARSELt(py)", "PASS" if st == 0 else "FAIL", v.value, "dlopen + init handle (2:4 matmul in cusparselt_smoke.cu)", p)
