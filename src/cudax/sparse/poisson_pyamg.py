# poisson_pyamg.py: CPU AMG baseline for Section cudax:sec:sparse. The 7-point Poisson matrix
# and right-hand side of poisson.h; PyAMG classical (Ruge-Stuben) AMG as a CG preconditioner,
# V(1,1) cycle, relative tolerance 1e-8 (same stopping rule as the AmgX runs). PyAMG is serial
# apart from what SciPy's sparse kernels do; it was installed into the cudax env for this test.
# usage: python poisson_pyamg.py <g> <rounds>
import sys, time, numpy as np, scipy.sparse as sp, pyamg

def poisson3d(g):
    T = sp.diags([-1.0, 2.0, -1.0], [-1, 0, 1], shape=(g, g))
    I = sp.identity(g)
    return (sp.kron(sp.kron(I, I), T) + sp.kron(sp.kron(I, T), I) + sp.kron(sp.kron(T, I), I)).tocsr()

g, rounds = int(sys.argv[1]), int(sys.argv[2])
A = poisson3d(g); A.sort_indices(); n = A.shape[0]
r = np.arange(n, dtype=np.uint64)
xt = np.sin(0.001 * np.arange(n)) + 0.1 * (((r * np.uint64(2654435761)) % np.uint64(2**32)) % np.uint64(1000)) / 1000.0
b = A @ xt
ts, tsol, tt = [], [], []
for k in range(rounds):
    t0 = time.perf_counter()
    ml = pyamg.ruge_stuben_solver(A, strength=('classical', {'theta': 0.25}), max_coarse=500)
    t1 = time.perf_counter()
    res = []
    x = ml.solve(b, tol=1e-8, accel='cg', maxiter=500, residuals=res, cycle='V')
    t2 = time.perf_counter()
    relres = np.linalg.norm(b - A @ x) / np.linalg.norm(b); relerr = np.linalg.norm(x - xt) / np.linalg.norm(xt)
    it = len(res) - 1
    print(f"round {k} setup {t1-t0:.4f} solve {t2-t1:.4f} s iters {it} levels {len(ml.levels)} "
          f"op_complexity {ml.operator_complexity():.2f} relres {relres:.2e} relerr {relerr:.2e}", flush=True)
    ts.append(t1 - t0); tsol.append(t2 - t1); tt.append(t2 - t0)
print(f"SUMMARY solver=pyamg_rs_cg g={g} n={n} nnz={A.nnz} setup_min {min(ts):.4f} solve_min {min(tsol):.4f} "
      f"total_min {min(tt):.4f} total_med {sorted(tt)[len(tt)//2]:.4f} iters {it} relres {relres:.2e} relerr {relerr:.2e}")
