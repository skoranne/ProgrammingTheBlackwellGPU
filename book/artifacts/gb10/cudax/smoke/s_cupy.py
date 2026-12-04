import cupy as cp, numpy as np
a = cp.random.rand(1024, dtype=cp.float32); f = cp.fft.fft(a); m = cp.random.rand(32, 32) + 32*cp.eye(32)
ok = abs(float(f[0].real) - float(a.sum())) < 1e-2 and float(cp.linalg.norm(m @ cp.linalg.inv(m) - cp.eye(32))) < 1e-10
print("cupy", "PASS" if ok else "FAIL", cp.__version__, "fft+inv on", cp.cuda.runtime.getDeviceProperties(0)["name"].decode())
