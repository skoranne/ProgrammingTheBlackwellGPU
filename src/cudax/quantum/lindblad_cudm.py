# lindblad_cudm.py: open-system dynamics of a transverse-field Ising chain with
# amplitude damping on every spin, d rho/dt = L(rho), with cuDensityMat
# (cuquantum.densitymat: Operator, DenseMixedState, compute_action) and a
# classical RK4 integrator written around it; NumPy baseline on the Arm CPU with
# the same integrator.
#   python lindblad_cudm.py check                     convention check, N = 3
#   python lindblad_cudm.py traj  8 400 out.json      <Z>(t) for t in [0, 4], GPU and CPU
#   python lindblad_cudm.py time  4,6,8,10,11,12 10 out.json   time per RK4 step
import sys, os, time, json
import numpy as np, cupy as cp
from cuquantum.densitymat import (WorkStream, DenseMixedState, DenseOperator,
                                  Operator, tensor_product)
sys.path.insert(0, os.path.dirname(__file__))
from qcommon import dump

J, HX, GAMMA, DT = 1.0, 0.7, 0.1, 0.01
Zm = np.diag([1.0, -1.0]).astype(np.complex128)
Xm = np.array([[0, 1], [1, 0]], np.complex128)
Sm = np.array([[0, 1], [0, 0]], np.complex128)       # sigma_- = |0><1|: decay to |0>
Nm = Sm.conj().T @ Sm                                 # |1><1|


def liouvillian(N):  # [lindblad]
    """L(rho) = -i[H, rho] + gamma sum_k (s_k rho s_k^+ - {s_k^+ s_k, rho}/2),
    H = J sum Z_k Z_k+1 + h sum X_k.  duality=True: the term acts on the bra side."""
    dims = (2,) * N
    Z, Xo, S, Sd, Nn = (DenseOperator(m) for m in (Zm, Xm, Sm, Sm.conj().T, Nm))
    H = tensor_product((Z, (0,)), (Z, (1,)), coeff=J)
    for k in range(1, N - 1):
        H += tensor_product((Z, (k,)), (Z, (k + 1,)), coeff=J)
    for k in range(N):
        H += tensor_product((Xo, (k,)), coeff=HX)
    D = tensor_product((S, (0,), (False,)), (Sd, (0,), (True,)), coeff=GAMMA)
    for k in range(1, N):
        D += tensor_product((S, (k,), (False,)), (Sd, (k,), (True,)), coeff=GAMMA)
    A = tensor_product((Nn, (0,)), coeff=-0.5 * GAMMA)
    for k in range(1, N):
        A += tensor_product((Nn, (k,)), coeff=-0.5 * GAMMA)
    return Operator(dims, (H, -1j, False), (H, +1j, True), (D, 1.0, False),
                    (A, 1.0, False), (A, 1.0, True))  # [/lindblad]


class GPUIntegrator:
    def __init__(self, N, rho0):
        self.ctx = WorkStream()
        self.L = liouvillian(N)
        self.st = {}
        for name in ("R", "T", "K"):
            s = DenseMixedState(self.ctx, (2,) * N, 1, "complex128")
            s.attach_storage(cp.zeros(s.storage_size, dtype="complex128"))
            self.st[name] = s
        self.R = self.st["R"].storage; self.T = self.st["T"].storage; self.K = self.st["K"].storage
        self.R[:] = cp.asarray(rho0.reshape(-1, order="F"))
        self.acc = cp.empty_like(self.R)
        self.L.prepare_action(self.ctx, self.st["T"])
        self.N = N

    def act(self, t):            # K = L(T)
        self.K[:] = 0
        self.L.compute_action(t, None, self.st["T"], self.st["K"])

    def step(self, t, dt):  # [rk4]
        R, T, K, acc = self.R, self.T, self.K, self.acc
        T[:] = R; self.act(t);              cp.add(R, (dt / 6) * K, out=acc)
        cp.add(R, (dt / 2) * K, out=T); self.act(t + dt / 2); acc += (dt / 3) * K
        cp.add(R, (dt / 2) * K, out=T); self.act(t + dt / 2); acc += (dt / 3) * K
        cp.add(R, dt * K, out=T);       self.act(t + dt);     acc += (dt / 6) * K
        R[:] = acc  # [/rk4]

    def rho(self):
        return cp.asnumpy(self.R).reshape(2 ** self.N, 2 ** self.N, order="F")

    def mz(self):
        d = cp.real(self.R.reshape(2 ** self.N, 2 ** self.N, order="F").diagonal())
        return float(cp.sum(d * cp.asarray(zsign(self.N))) / self.N)


def zsign(N):
    idx = np.arange(2 ** N)
    return sum(1 - 2 * ((idx >> k) & 1) for k in range(N)).astype(np.float64)


class CPUIntegrator:
    """Same L on a 2^N x 2^N matrix (row = ket index, bit k = spin k), applied site by site."""
    def __init__(self, N, rho0):
        self.N, self.M = N, rho0.astype(np.complex128).copy()
        idx = np.arange(2 ** N)
        b = [(idx >> k) & 1 for k in range(N)]
        self.hzz = J * sum((1 - 2 * b[k]) * (1 - 2 * b[k + 1]) for k in range(N - 1)).astype(np.float64)
        self.nd = sum(b).astype(np.float64)

    def act(self, M):
        N, D = self.N, 2 ** self.N
        out = -1j * (self.hzz[:, None] * M - M * self.hzz[None, :])
        out -= 0.5 * GAMMA * (self.nd[:, None] * M + M * self.nd[None, :])
        for k in range(N):
            hi, lo = 2 ** (N - 1 - k), 2 ** k
            T = M.reshape(hi, 2, lo, D)                       # X_k from the left
            XL = T[:, ::-1, :, :].reshape(D, D)
            T = M.reshape(D, hi, 2, lo)                       # X_k from the right
            XR = T[:, :, ::-1, :].reshape(D, D)
            out += -1j * HX * (XL - XR)
            T6 = M.reshape(hi, 2, lo, hi, 2, lo)              # s rho s^+
            jump = np.zeros_like(T6)
            jump[:, 0, :, :, 0, :] = T6[:, 1, :, :, 1, :]
            out += GAMMA * jump.reshape(D, D)
        return out

    def step(self, t, dt):
        M = self.M
        k1 = self.act(M); k2 = self.act(M + dt / 2 * k1)
        k3 = self.act(M + dt / 2 * k2); k4 = self.act(M + dt * k3)
        self.M = M + dt / 6 * (k1 + 2 * k2 + 2 * k3 + k4)

    def mz(self):
        return float(np.real(np.diagonal(self.M)) @ zsign(self.N) / self.N)


def initial(N):
    rho = np.zeros((2 ** N, 2 ** N), np.complex128)
    rho[-1, -1] = 1.0                    # all spins in |1>
    return rho


mode = sys.argv[1]
if mode == "check":
    N = 3
    rng = np.random.default_rng(0)
    A = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    rho = A @ A.conj().T; rho /= np.trace(rho)
    g = GPUIntegrator(N, rho); g.T[:] = g.R; g.act(0.0)
    Kg = cp.asnumpy(g.K).reshape(8, 8, order="F")
    Kc = CPUIntegrator(N, rho).act(rho)
    print(json.dumps(dict(check="action", max_abs_diff=float(np.max(np.abs(Kg - Kc))),
                          trace_of_L=complex(np.trace(Kg)).real)))
elif mode == "traj":
    N, steps, out = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
    g, c = GPUIntegrator(N, initial(N)), CPUIntegrator(N, initial(N))
    ts, zg, zc = [0.0], [g.mz()], [c.mz()]
    tg = tc = 0.0
    for s in range(steps):
        t0 = time.perf_counter(); g.step(s * DT, DT); cp.cuda.Device().synchronize(); tg += time.perf_counter() - t0
        t0 = time.perf_counter(); c.step(s * DT, DT); tc += time.perf_counter() - t0
        ts.append((s + 1) * DT); zg.append(g.mz()); zc.append(c.mz())
    rg = g.rho()
    res = dict(N=N, steps=steps, dt=DT, J=J, h=HX, gamma=GAMMA, t=ts, mz_gpu=zg, mz_cpu=zc,
               max_diff_mz=float(np.max(np.abs(np.array(zg) - np.array(zc)))),
               max_diff_rho=float(np.max(np.abs(rg - c.M))), trace_gpu=float(np.real(np.trace(rg))),
               min_eig_gpu=float(np.min(np.linalg.eigvalsh((rg + rg.conj().T) / 2))),
               purity_gpu=float(np.real(np.trace(rg @ rg))), t_gpu=tg, t_cpu=tc)
    print(json.dumps({k: v for k, v in res.items() if k not in ("t", "mz_gpu", "mz_cpu")}))
    dump(out, res)
else:
    nlist = [int(x) for x in sys.argv[2].split(",")]
    steps, out = int(sys.argv[3]), sys.argv[4]
    CPUMAX = float(os.environ.get("LB_CPUMAX", "30"))
    res = {"runs": []}
    cpu_on = True
    for N in nlist:
        rec = dict(N=N, rho_MiB=16 * 4 ** N / 2 ** 20, steps=steps)
        t0 = time.perf_counter(); g = GPUIntegrator(N, initial(N)); cp.cuda.Device().synchronize()
        rec["t_gpu_setup"] = time.perf_counter() - t0
        g.step(0.0, DT); cp.cuda.Device().synchronize()            # warm-up
        ts = []
        for s in range(steps):
            t0 = time.perf_counter(); g.step(s * DT, DT); cp.cuda.Device().synchronize()
            ts.append(time.perf_counter() - t0)
        rec.update(t_gpu_step=min(ts), t_gpu_step_med=float(np.median(ts)), mz_gpu=g.mz())
        del g; cp.get_default_memory_pool().free_all_blocks()
        if cpu_on:
            c = CPUIntegrator(N, initial(N)); c.step(0.0, DT)
            tc = []
            for s in range(max(2, steps // 5)):
                t0 = time.perf_counter(); c.step(s * DT, DT); tc.append(time.perf_counter() - t0)
            rec.update(t_cpu_step=min(tc), t_cpu_step_med=float(np.median(tc)))
            if min(tc) * steps > CPUMAX:
                cpu_on = False
        res["runs"].append(rec); print(json.dumps(rec), flush=True)
        dump(out, res)
