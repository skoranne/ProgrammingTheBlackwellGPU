# cuDSS through nvmath.sparse (direct sparse solver)
import cupy as cp, cupyx.scipy.sparse as sp, nvmath
n = 1024; A = sp.diags([-1.0, 4.0, -1.0], [-1, 0, 1], shape=(n, n), format='csr'); b = cp.ones((n, 1))
x = nvmath.sparse.advanced.direct_solver(A, b)
ok = float(cp.linalg.norm(A @ x - b)) < 1e-10
print("cuDSS", "PASS" if ok else "FAIL", "via nvmath", nvmath.__version__, "tridiag n=1024 residual", float(cp.linalg.norm(A @ x - b)))
