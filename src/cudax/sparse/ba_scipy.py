# ba_scipy.py: CPU baseline for the cuNLS bundle adjustment (cunls_ba.cpp): the same scene
# (dumped by cunls_ba), solved by SciPy least_squares (trust-region reflective, sparse
# finite-difference Jacobian with the known sparsity, LSMR inner solver), as in the
# SciPy cookbook "Large-scale bundle adjustment". Cameras 0 and 1 fixed, double precision.
# usage: python ba_scipy.py <dump.bin> <rounds>
import sys, time, numpy as np
from scipy.optimize import least_squares
from scipy.sparse import lil_matrix
from scipy.spatial.transform import Rotation

f = open(sys.argv[1], 'rb'); P, N = np.frombuffer(f.read(16), np.uint64).astype(int)
rd = lambda cnt: np.frombuffer(f.read(4 * cnt), np.float32).astype(np.float64)
gt_T = rd(16 * P).reshape(P, 4, 4); T0 = rd(16 * P).reshape(P, 4, 4)
gt_X = rd(3 * N).reshape(N, 3); X0 = rd(3 * N).reshape(N, 3); obs = rd(2 * P * N).reshape(P, N, 2)
rounds = int(sys.argv[2])
# unknowns: camera_from_world (rotation vector, translation) of the free cameras 2..P-1, then the points
def cfw(T):                       # world_from_camera -> (R, t) of camera_from_world
    R = T[:3, :3].T; return R, -R @ T[:3, 3]
fixed = [cfw(T0[c]) for c in range(2)]
def pack(T, X):
    cams = []
    for c in range(2, P):
        R, t = cfw(T[c]); cams += list(Rotation.from_matrix(R).as_rotvec()) + list(t)
    return np.concatenate([np.array(cams), X.ravel()])
nc = 6 * (P - 2)
def residuals(z):
    X = z[nc:].reshape(N, 3); res = np.empty((P, N, 2))
    for c in range(P):
        if c < 2: R, t = fixed[c]
        else: R = Rotation.from_rotvec(z[6 * (c - 2):6 * (c - 2) + 3]).as_matrix(); t = z[6 * (c - 2) + 3:6 * (c - 1)]
        pc = X @ R.T + t; res[c] = pc[:, :2] / pc[:, 2:3] - obs[c]
    return res.ravel()
S = lil_matrix((2 * P * N, nc + 3 * N), dtype=int)
for c in range(P):
    for j in range(N):
        r = 2 * (c * N + j)
        if c >= 2: S[r:r + 2, 6 * (c - 2):6 * (c - 1)] = 1
        S[r:r + 2, nc + 3 * j:nc + 3 * j + 3] = 1
z0 = pack(T0, X0); ts = []
for k in range(rounds):
    t0 = time.perf_counter()
    sol = least_squares(residuals, z0, jac_sparsity=S, method='trf', x_scale='jac', ftol=1e-10, xtol=1e-10, gtol=1e-10, max_nfev=200)
    ts.append(time.perf_counter() - t0)
    X = sol.x[nc:].reshape(N, 3)
    print(f"round {k} {ts[-1]:.4f} s nfev {sol.nfev} cost {0.5*np.sum(residuals(z0)**2):.3e} -> {sol.cost:.3e} "
          f"point_mse {np.mean(np.sum((X0-gt_X)**2,1)):.3e} -> {np.mean(np.sum((X-gt_X)**2,1)):.3e}", flush=True)
print(f"SUMMARY scipy P {P} N {N} obs {P*N} unknowns {nc+3*N} min {min(ts):.4f} med {sorted(ts)[len(ts)//2]:.4f} nfev {sol.nfev} final_cost {sol.cost:.3e}")
