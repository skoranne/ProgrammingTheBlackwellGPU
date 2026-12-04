import nvmath, cupy as cp
a = cp.random.rand(32, 32, dtype=cp.float32); b = cp.random.rand(32, 32, dtype=cp.float32)
c = nvmath.linalg.advanced.matmul(a, b); x = cp.random.rand(1024).astype(cp.complex64); X = nvmath.fft.fft(x)
ok = float(cp.abs(c - a @ b).max()) < 1e-4 and float(cp.abs(X - cp.fft.fft(x)).max()) < 1e-3
print("nvmath-python", "PASS" if ok else "FAIL", nvmath.__version__, "matmul(cuBLASLt)+fft(cuFFT)")
