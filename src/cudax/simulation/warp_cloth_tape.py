# warp_cloth_tape.py : differentiable mass-spring cloth in NVIDIA Warp (wp.Tape).
# A G x G cloth is thrown with one initial velocity v0 (a vec3 shared by all particles) and integrated
# for T semi-implicit Euler steps under gravity with damped springs.  Two losses:
#   com    : |centre of mass at T - target|^2.  Internal forces cancel, so com_T = com_0 + T dt v0 + g dt^2 T(T+1)/2
#            and dL/dv0 = 2 (com_T - target) T dt exactly: an analytic check of the tape gradient;
#   corner : |x_corner(T) - target|^2, which depends on the springs: checked by central differences.
# Then gradient descent on v0 for the corner loss, and timing of forward vs forward+backward on GPU and CPU.
# Usage: python warp_cloth_tape.py [check|time]
import sys, time
import numpy as np
import warp as wp

DT = 1.0 / 600.0
GRAV = wp.constant(wp.vec3(0.0, -9.81, 0.0))


@wp.kernel
def set_velocity(v0: wp.array(dtype=wp.vec3), v: wp.array(dtype=wp.vec3)):
    v[wp.tid()] = v0[0]


@wp.kernel
def spring_forces(x: wp.array(dtype=wp.vec3), v: wp.array(dtype=wp.vec3), idx: wp.array2d(dtype=int),
                  rest: wp.array(dtype=float), ke: float, kd: float, f: wp.array(dtype=wp.vec3)):
    s = wp.tid()
    i = idx[s, 0]
    j = idx[s, 1]
    d = x[j] - x[i]
    l = wp.length(d)
    dir = d / l
    fs = dir * (ke * (l - rest[s]) + kd * wp.dot(v[j] - v[i], dir))
    wp.atomic_add(f, i, fs)
    wp.atomic_sub(f, j, fs)


@wp.kernel
def integrate(x: wp.array(dtype=wp.vec3), v: wp.array(dtype=wp.vec3), f: wp.array(dtype=wp.vec3),
              inv_m: float, dt: float, x1: wp.array(dtype=wp.vec3), v1: wp.array(dtype=wp.vec3)):
    i = wp.tid()
    vn = v[i] + (f[i] * inv_m + GRAV) * dt
    v1[i] = vn
    x1[i] = x[i] + vn * dt


@wp.kernel
def com_loss(x: wp.array(dtype=wp.vec3), n: int, target: wp.vec3, com: wp.array(dtype=wp.vec3),
             loss: wp.array(dtype=float)):
    i = wp.tid()
    wp.atomic_add(com, 0, x[i] / float(n))


@wp.kernel
def sq_dist(c: wp.array(dtype=wp.vec3), k: int, target: wp.vec3, loss: wp.array(dtype=float)):
    d = c[k] - target
    loss[0] = wp.dot(d, d)


class Cloth:
    def __init__(self, g, steps, device):
        self.g, self.n, self.T, self.dev = g, g * g, steps, device
        h = 1.0 / (g - 1)
        X, Z = np.meshgrid(np.arange(g) * h, np.arange(g) * h, indexing="ij")
        self.x0 = np.stack([X.ravel(), np.ones(self.n), Z.ravel()], 1).astype(np.float32)
        sp = []
        for a in range(g):
            for b in range(g):
                k = a * g + b
                if b + 1 < g: sp.append((k, k + 1))
                if a + 1 < g: sp.append((k, k + g))
                if a + 1 < g and b + 1 < g: sp.append((k, k + g + 1))
                if a + 1 < g and b > 0: sp.append((k, k + g - 1))
        sp = np.array(sp, dtype=np.int32)
        self.ns = len(sp)
        self.idx = wp.array(sp, dtype=int, device=device)
        self.rest = wp.array(np.linalg.norm(self.x0[sp[:, 1]] - self.x0[sp[:, 0]], axis=1).astype(np.float32),
                             dtype=float, device=device)
        self.ke, self.kd, self.inv_m = 1.0e4 / self.n, 20.0 / self.n, float(self.n)   # total mass 1; omega*dt < 1
        rg = True
        self.x = [wp.array(self.x0, dtype=wp.vec3, device=device, requires_grad=rg)] + \
                 [wp.zeros(self.n, dtype=wp.vec3, device=device, requires_grad=rg) for _ in range(steps)]
        self.v = [wp.zeros(self.n, dtype=wp.vec3, device=device, requires_grad=rg) for _ in range(steps + 1)]
        self.f = [wp.zeros(self.n, dtype=wp.vec3, device=device, requires_grad=rg) for _ in range(steps)]
        self.com = wp.zeros(1, dtype=wp.vec3, device=device, requires_grad=rg)
        self.loss = wp.zeros(1, dtype=float, device=device, requires_grad=rg)

    def forward(self, v0, kind, target):
        d = self.dev
        wp.launch(set_velocity, dim=self.n, inputs=[v0], outputs=[self.v[0]], device=d)
        for t in range(self.T):
            self.f[t].zero_()
            wp.launch(spring_forces, dim=self.ns, inputs=[self.x[t], self.v[t], self.idx, self.rest, self.ke, self.kd],
                      outputs=[self.f[t]], device=d)
            wp.launch(integrate, dim=self.n, inputs=[self.x[t], self.v[t], self.f[t], self.inv_m, DT],
                      outputs=[self.x[t + 1], self.v[t + 1]], device=d)
        xT = self.x[self.T]
        if kind == "com":
            self.com.zero_()
            wp.launch(com_loss, dim=self.n, inputs=[xT, self.n, target], outputs=[self.com, self.loss], device=d)
            wp.launch(sq_dist, dim=1, inputs=[self.com, 0, target], outputs=[self.loss], device=d)
        else:
            wp.launch(sq_dist, dim=1, inputs=[xT, self.n - 1, target], outputs=[self.loss], device=d)
        return self.loss

    def loss_and_grad(self, v0np, kind, target):
        v0 = wp.array([v0np], dtype=wp.vec3, device=self.dev, requires_grad=True)
        tape = wp.Tape()
        with tape:
            l = self.forward(v0, kind, target)
        tape.backward(l)
        g = v0.grad.numpy()[0].copy()
        val = float(l.numpy()[0])
        tape.zero()
        return val, g

    def loss_only(self, v0np, kind, target):
        v0 = wp.array([v0np], dtype=wp.vec3, device=self.dev)
        return float(self.forward(v0, kind, target).numpy()[0])


def check():
    G, T = 32, 300
    c = Cloth(G, T, "cuda:0")
    target = wp.vec3(2.0, 0.5, 0.5)
    v0 = np.array([1.0, 2.0, 0.3], dtype=np.float32)
    # analytic gradient of the com loss
    L, g = c.loss_and_grad(v0, "com", target)
    com0 = c.x0.mean(0).astype(np.float64)
    comT = com0 + T * DT * v0 + np.array([0, -9.81, 0]) * DT * DT * T * (T + 1) / 2
    ga = 2 * (comT - np.array([2.0, 0.5, 0.5])) * T * DT
    print(f"check com G={G} T={T} loss={L:.6g} analytic_loss={np.sum((comT - [2, .5, .5])**2):.6g} "
          f"tape_grad={g} analytic_grad={ga} max_rel_err={np.max(np.abs(g - ga)) / np.max(np.abs(ga)):.3g}")
    # central differences for the corner loss
    L, g = c.loss_and_grad(v0, "corner", target)
    fd = np.zeros(3)
    for h in (1e-1, 1e-2):
        for k in range(3):
            e = np.zeros(3, np.float32); e[k] = h
            fd[k] = (c.loss_only(v0 + e, "corner", target) - c.loss_only(v0 - e, "corner", target)) / (2 * h)
        print(f"check corner h={h} loss={L:.6g} tape_grad={g} fd_grad={fd} "
              f"max_rel_err={np.max(np.abs(g - fd)) / np.max(np.abs(fd)):.3g}")
    # gradient descent on v0 for the corner loss
    v = np.zeros(3, np.float32)
    lr = 0.05
    for it in range(41):
        L, g = c.loss_and_grad(v, "corner", target)
        if it % 5 == 0:
            print(f"descent it={it} loss={L:.6g} v0={v}")
        v = (v - lr * g).astype(np.float32)


def timing():
    print("# time G particles springs T device forward_s fwd_tape_bwd_s ratio")
    target = wp.vec3(2.0, 0.5, 0.5)
    v0 = np.array([1.0, 2.0, 0.3], dtype=np.float32)
    for G in (16, 32, 64, 128, 256):
        for dev in ("cuda:0", "cpu"):
            if dev == "cpu" and G > 64:
                continue
            T = 300 if G <= 128 else 100
            c = Cloth(G, T, dev)
            c.loss_and_grad(v0, "corner", target)          # JIT + warm-up
            bf, bb = 1e30, 1e30
            for r in range(5 if dev != "cpu" else 2):
                wp.synchronize_device(dev); t = time.perf_counter()
                c.loss_only(v0, "corner", target)
                bf = min(bf, time.perf_counter() - t)
                wp.synchronize_device(dev); t = time.perf_counter()
                c.loss_and_grad(v0, "corner", target)
                bb = min(bb, time.perf_counter() - t)
            print(f"time {G} {c.n} {c.ns} {T} {dev} {bf:.5g} {bb:.5g} {bb / bf:.3g}", flush=True)


def graphs():
    # the same passes captured once in a CUDA graph and replayed: removes the per-launch Python/driver overhead
    print("# graph G particles springs T forward_s fwd_tape_bwd_s ratio (CUDA graph replay)")
    target = wp.vec3(2.0, 0.5, 0.5)
    v0np = np.array([1.0, 2.0, 0.3], dtype=np.float32)
    for G in (16, 32, 64, 128, 256):
        T = 300 if G <= 128 else 100
        c = Cloth(G, T, "cuda:0")
        v0 = wp.array([v0np], dtype=wp.vec3, device="cuda:0", requires_grad=True)
        c.forward(v0, "corner", target)                       # JIT before capture
        with wp.ScopedCapture() as cf:
            c.forward(v0, "corner", target)
        tape = wp.Tape()
        with wp.ScopedCapture() as cb:
            with tape:
                l = c.forward(v0, "corner", target)
            tape.backward(l)
        wp.capture_launch(cb.graph); wp.synchronize()
        g_graph = v0.grad.numpy()[0].copy()
        _, g_eager = c.loss_and_grad(v0np, "corner", target)
        bf, bb = 1e30, 1e30
        for r in range(5):
            wp.synchronize(); t = time.perf_counter(); wp.capture_launch(cf.graph); wp.synchronize()
            bf = min(bf, time.perf_counter() - t)
            tape.zero()
            wp.synchronize(); t = time.perf_counter(); wp.capture_launch(cb.graph); wp.synchronize()
            bb = min(bb, time.perf_counter() - t)
        print(f"graph {G} {c.n} {c.ns} {T} {bf:.5g} {bb:.5g} {bb / bf:.3g} grad_graph={g_graph} grad_eager={g_eager}",
              flush=True)


if __name__ == "__main__":
    wp.init()
    {"check": check, "time": timing, "graph": graphs}[sys.argv[1] if len(sys.argv) > 1 else "check"]()
