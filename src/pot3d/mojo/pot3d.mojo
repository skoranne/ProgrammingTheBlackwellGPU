# pot3d.mojo -- Mojo GPU port of POT3D's validation solve, following ../pot3d.jl (module Pot3D)
# and ../pot3d_cuda.jl (one GPU kernel per each3/each1 call, same per-point bodies).
#
#   pot3d_mojo [--cpu [--threads T]] [--fref DIR] [--label CASE] NR NT NP [REPS]
#   (tiny 18 34 66, small 34 66 130, medium 66 130 258); default GPU, --cpu = multicore CPU
#   (sync_parallelize, T tasks, default 8 as `julia -t 8`); --fref DIR compares with a Fortran
#   run directory as pot3d.jl --fref (phi, residual history, energies).
#
# Host: genmesh / build_mesh, validation_flux, load_matrix!, load_prec! (Float32-rounded point
# Jacobi, as POT3D's r_typ_pc = REAL32), magnetic_energy and the analytic-error check, all in
# pot3d.jl's loop order with the same left-to-right operation order.  The transcendental
# functions of the mesh set-up call the C library (glibc on Linux), as vx-cpp does.
# Device: potfld = fill, set_boundary_points, seam, delsq, neg, PCG (cgsolve), unpack, boundary.
# Dot products: one fused kernel (x*y, fixed grid-stride partial per thread, shared-memory tree
# per block) + a one-block tree over the block partials that writes the result into a device
# scalar slot; thread 0 of that kernel then computes alpha (or beta) as one division of two slots,
# as pot3d.jl does on the host.  The host reads back only the scalar slots (40 bytes) once per
# iteration for the convergence test.  The reduction order is fixed, so runs are
# bit-reproducible; it differs from CUBLAS (pot3d_cuda.jl) and from NESL's sequential fold.
# No FMA contraction: Mojo contracts a*b+c by default (--fp-mode=contract=fast), so BUILD.bazel
# passes --fp-mode=contract=off; the arithmetic is written in pot3d.jl's order.  `pot3d_mojo
# --asm` dumps the PTX of the main kernels into the current directory to check (no fma.rn.f64;
# mul/add carry an explicit .rn, which ptxas does not fuse).
#
# Timing: solve_s = potfld (fill .. final seam + device sync), exactly pot3d.jl's timed region;
# pcg_s = cgsolve only (device synced before and after), which is what pot3d.nesl times.
# With REPS > 1 the solve is repeated; first_s is the first repetition (includes the driver's
# first-launch cost of each kernel), solve_s / pcg_s are the best repetition.
from std.math import ceildiv, sqrt
from std.math.constants import pi
from std.ffi import external_call
from std.sys import argv, has_accelerator
from std.time import perf_counter
from std.memory import unsafe_stack_allocation
from std.origin import MutUntrackedOrigin
from max.gpu import block_idx, block_dim, thread_idx
from max.gpu.sync import barrier
from max.gpu.host import DeviceContext
from max.algorithm import sync_parallelize

comptime TPB = 256  # threads per block of the each3/each1 kernels (as pot3d_cuda.jl)
comptime DB = 512  # dot product: blocks of the partial kernel = threads of the final kernel
comptime F64P = Pointer[Float64, MutUntrackedOrigin]

# device scalar slots
comptime S_R0 = 0  # rdotr, even iterations
comptime S_R1 = 1  # rdotr, odd iterations
comptime S_BB = 2  # bdotb
comptime S_PAP = 3  # pdotap
comptime S_AB = 4  # alpha (after the p.ap dot) or beta (after the r.z dot)


def c_exp(x: Float64) -> Float64:
    return external_call["exp", Float64](x)


def c_log(x: Float64) -> Float64:
    return external_call["log", Float64](x)


def c_sin(x: Float64) -> Float64:
    return external_call["sin", Float64](x)


def c_cos(x: Float64) -> Float64:
    return external_call["cos", Float64](x)


# ---------------------------------------------------------------------------- kernels
# Index arithmetic is 32-bit (as pot3d_cuda.jl's Int32): 64-bit integer division is emulated on
# the GPU and costs more than the memory traffic of the small case.  Offsets fit in Int32 up to
# the large case (7 N = 1.2e8).
@always_inline
def gid() -> Int32:
    return Int32(block_idx.x) * Int32(block_dim.x) + Int32(thread_idx.x)


# unpack_scalar: s(i+1,j+1,k+1) = x(i,j,k) on the interior
def k_unpack(n1: Int32, n2: Int32, n3: Int32, nr: Int32, nt: Int32, s: F64P, x: F64P):
    var n12 = n1 * n2
    var t = gid()
    if t < n12 * n3:
        var k = t // n12
        var r = t - k * n12
        var j = r // n1
        var i = r - j * n1
        s[unsafe_offset=Int((i + 1) + nr * ((j + 1) + nt * (k + 1)))] = x[unsafe_offset=Int(t)]


# set_boundary_points, radial part: j = 2..nt-1, k = 2..np-1 (1-based)
def k_radial(
    n2: Int32, n3: Int32, nr: Int32, nt: Int32,
    x: F64P, vmask: Float64, br0: F64P, br1: F64P, dr1: Float64, drn: Float64,
):
    var t = gid()
    if t < n2 * n3:
        var k = t // n2
        var j = t - k * n2
        var jk = Int((j + 1) + nt * (k + 1))
        var b = Int(nr) * jk
        var nr_ = Int(nr)
        x[unsafe_offset=b] = x[unsafe_offset=b + 1] - (vmask * br0[unsafe_offset=jk]) * dr1
        x[unsafe_offset=b + nr_ - 1] = x[unsafe_offset=b + nr_ - 2] + (vmask * br1[unsafe_offset=jk]) * drn


# set_boundary_points, m=0 pole averages: sum0(i), sum1(i), sequential in k
def k_polesum(nr: Int32, nt: Int32, np: Int32, x: F64P, sum0: F64P, sum1: F64P, dph: F64P, pl_i: Float64):
    var i = gid()
    if i < nr:
        var s0: Float64 = 0.0
        var s1: Float64 = 0.0
        var nrt = nr * nt
        var o0 = i + nr
        var o1 = i + nr * (nt - 2)
        for k in range(Int32(1), np - 1):
            var d = dph[unsafe_offset=Int(k)]
            s0 = s0 + (x[unsafe_offset=Int(o0 + nrt * k)] * d) * pl_i
            s1 = s1 + (x[unsafe_offset=Int(o1 + nrt * k)] * d) * pl_i
        sum0[unsafe_offset=Int(i)] = s0
        sum1[unsafe_offset=Int(i)] = s1


def k_poleset(nr: Int32, n3: Int32, nt: Int32, x: F64P, sum0: F64P, sum1: F64P):
    var t = gid()
    if t < nr * n3:
        var k = t // nr
        var i = t - k * nr
        var b = Int(i + nr * nt * (k + 1))
        var nr_ = Int(nr)
        var nt_ = Int(nt)
        x[unsafe_offset=b] = 2.0 * sum0[unsafe_offset=Int(i)] - x[unsafe_offset=b + nr_]
        x[unsafe_offset=b + nr_ * (nt_ - 1)] = 2.0 * sum1[unsafe_offset=Int(i)] - x[unsafe_offset=b + nr_ * (nt_ - 2)]


# seam_hhh on one rank: periodic phi copies
def k_seam(nr: Int32, nt: Int32, np: Int32, x: F64P):
    var nrt = nr * nt
    var t = gid()
    if t < nrt:
        x[unsafe_offset=Int(t)] = x[unsafe_offset=Int(t + nrt * (np - 2))]
        x[unsafe_offset=Int(t + nrt * (np - 1))] = x[unsafe_offset=Int(t + nrt)]


# delsq: y(i,j,k) = sum_m a(i,j,k,m) * x(neighbour_m), in POT3D's order, left to right
def k_delsq(n1: Int32, n2: Int32, n3: Int32, nr: Int32, nt: Int32, y: F64P, x: F64P, a: F64P):
    var n12 = n1 * n2
    var t = gid()
    if t < n12 * n3:
        var k = t // n12
        var r = t - k * n12
        var j = r // n1
        var i = r - j * n1
        var nrt = Int(nr * nt)
        var nr_ = Int(nr)
        var n = Int(n12 * n3)
        var c = Int((i + 1) + nr * (j + 1) + nr * nt * (k + 1))
        var u = Int(t)
        var s = a[unsafe_offset=u] * x[unsafe_offset=c - nrt]
        s = s + a[unsafe_offset=u + n] * x[unsafe_offset=c - nr_]
        s = s + a[unsafe_offset=u + 2 * n] * x[unsafe_offset=c - 1]
        s = s + a[unsafe_offset=u + 3 * n] * x[unsafe_offset=c]
        s = s + a[unsafe_offset=u + 4 * n] * x[unsafe_offset=c + 1]
        s = s + a[unsafe_offset=u + 5 * n] * x[unsafe_offset=c + nr_]
        s = s + a[unsafe_offset=u + 6 * n] * x[unsafe_offset=c + nrt]
        y[unsafe_offset=u] = s


def k_copy(n: Int32, y: F64P, x: F64P):
    var i = gid()
    if i < n:
        y[unsafe_offset=Int(i)] = x[unsafe_offset=Int(i)]


def k_neg(n: Int32, y: F64P):
    var i = gid()
    if i < n:
        y[unsafe_offset=Int(i)] = -y[unsafe_offset=Int(i)]


def k_prec(n: Int32, x: F64P, a_i: F64P):
    var i = gid()
    if i < n:
        x[unsafe_offset=Int(i)] = a_i[unsafe_offset=Int(i)] * x[unsafe_offset=Int(i)]


def k_rmap(n: Int32, r: F64P, p: F64P, ap: F64P):  # r = r - ap ; p = r
    var i = gid()
    if i < n:
        var v = r[unsafe_offset=Int(i)] - ap[unsafe_offset=Int(i)]
        r[unsafe_offset=Int(i)] = v
        p[unsafe_offset=Int(i)] = v


# x += alpha p ; r -= alpha ap ; ap = r   (alpha = sc[S_AB], written by k_dotf)
def k_update(n: Int32, x: F64P, r: F64P, p: F64P, ap: F64P, sc: F64P):
    var i = gid()
    if i < n:
        var u = Int(i)
        var alphai = sc[unsafe_offset=S_AB]
        x[unsafe_offset=u] = x[unsafe_offset=u] + alphai * p[unsafe_offset=u]
        var v = r[unsafe_offset=u] - alphai * ap[unsafe_offset=u]
        r[unsafe_offset=u] = v
        ap[unsafe_offset=u] = v


# p = beta p + ap   (beta = sc[S_AB], written by k_dotf)
def k_pupdate(n: Int32, p: F64P, ap: F64P, sc: F64P):
    var i = gid()
    if i < n:
        var u = Int(i)
        var betai = sc[unsafe_offset=S_AB]
        p[unsafe_offset=u] = betai * p[unsafe_offset=u] + ap[unsafe_offset=u]


# dot, stage 1: DB blocks x TPB threads; thread sums x*y over a fixed grid stride, then a tree
def k_dotp(n: Int32, x: F64P, y: F64P, part: F64P):
    var sh = unsafe_stack_allocation[TPB, Float64, address_space=.shared]()
    var tid = Int(thread_idx.x)
    var i = Int32(block_idx.x) * TPB + Int32(tid)
    var s: Float64 = 0.0
    while i < n:
        s = s + x[unsafe_offset=Int(i)] * y[unsafe_offset=Int(i)]
        i += DB * TPB
    sh[unsafe_offset=tid] = s
    barrier()
    var h = TPB // 2
    while h > 0:
        if tid < h:
            sh[unsafe_offset=tid] = sh[unsafe_offset=tid] + sh[unsafe_offset=tid + h]
        barrier()
        h //= 2
    if tid == 0:
        part[unsafe_offset=Int(block_idx.x)] = sh[unsafe_offset=0]


# dot, stage 2: one block of DB threads, tree over the DB partials -> sc[slot]; then, if
# num >= 0, the CG scalar sc[S_AB] = sc[num] / sc[den] (alpha or beta, one division, as the host
# division in pot3d.jl)
def k_dotf(part: F64P, sc: F64P, slot: Int32, num: Int32, den: Int32):
    var sh = unsafe_stack_allocation[DB, Float64, address_space=.shared]()
    var tid = Int(thread_idx.x)
    sh[unsafe_offset=tid] = part[unsafe_offset=tid]
    barrier()
    var h = DB // 2
    while h > 0:
        if tid < h:
            sh[unsafe_offset=tid] = sh[unsafe_offset=tid] + sh[unsafe_offset=tid + h]
        barrier()
        h //= 2
    if tid == 0:
        sc[unsafe_offset=Int(slot)] = sh[unsafe_offset=0]
        if num >= 0:
            sc[unsafe_offset=S_AB] = sc[unsafe_offset=Int(num)] / sc[unsafe_offset=Int(den)]


# ---------------------------------------------------------------------------- host: mesh
def genmesh1(nc: Int, c0: Float64, c1: Float64, ratio: Float64) -> List[Float64]:
    """Genmesh for one segment (POT3D nfilt=0, no shift); 1-based, element 0 unused."""
    var c = List[Float64](length=nc + 1, fill=0.0)
    var eps = 1.0e-5
    var a = c_log(ratio) / (1.0 - 0.0)
    var dxi = 1.0 / (Float64(nc) - 1.0)
    c[1] = c0
    for j in range(2, nc):
        var xiv = Float64(j - 1) * dxi
        var d = xiv - 0.0
        var d1 = 1.0 - 0.0
        var da = a * d
        var da1 = a * d1
        var fac: Float64
        if abs(da1) < eps:
            fac = (d * (1.0 + 0.5 * da)) / (d1 * (1.0 + 0.5 * da1))
        else:
            fac = (c_exp(da) - 1.0) / (ratio - 1.0)
        c[j] = c0 + (c1 - c0) * fac
    c[nc] = c1
    return c^


def zeros(n: Int) -> List[Float64]:
    return List[Float64](length=n + 1, fill=0.0)


struct Mesh(Movable):
    var nr: Int
    var nt: Int
    var np: Int
    var r: List[Float64]
    var dr: List[Float64]
    var rh: List[Float64]
    var drh: List[Float64]
    var r2: List[Float64]
    var dr_i: List[Float64]
    var t: List[Float64]
    var dt: List[Float64]
    var th: List[Float64]
    var dth: List[Float64]
    var st: List[Float64]
    var sth: List[Float64]
    var cth: List[Float64]
    var dt_i: List[Float64]
    var sth_i: List[Float64]
    var dp: List[Float64]
    var dph: List[Float64]
    var cph: List[Float64]
    var dp_i: List[Float64]
    var dr1: Float64
    var drn: Float64
    var r0: Float64
    var r1: Float64

    def __init__(out self, nr: Int, nt: Int, np: Int):
        """Set_global_mesh + set_local_mesh_r/_tp for one rank (1-based arrays)."""
        var r0 = 1.0
        var r1 = 2.5
        var drratio = 2.5
        var pl = 2.0 * Float64(pi)
        var nrm1 = nr - 1
        var ntm1 = nt - 1
        var npm1 = np - 1
        var r = genmesh1(nrm1, r0, r1, drratio)
        var rh = zeros(nr)
        var drh = zeros(nr)
        for i in range(2, nrm1 + 1):
            rh[i] = 0.5 * (r[i] + r[i - 1])
            drh[i] = r[i] - r[i - 1]
        rh[1] = rh[2] - drh[2]
        rh[nr] = rh[nrm1] + drh[nrm1]
        drh[1] = drh[2]
        drh[nr] = drh[nrm1]
        var dr = zeros(nrm1)
        for i in range(1, nrm1 + 1):
            dr[i] = rh[i + 1] - rh[i]
        var t = genmesh1(ntm1, 0.0, Float64(pi), 1.0)
        var th = zeros(nt)
        var dth = zeros(nt)
        for j in range(2, ntm1 + 1):
            th[j] = 0.5 * (t[j] + t[j - 1])
            dth[j] = t[j] - t[j - 1]
        th[1] = th[2] - dth[2]
        th[nt] = th[ntm1] + dth[ntm1]
        dth[1] = dth[2]
        dth[nt] = dth[ntm1]
        var dt = zeros(ntm1)
        for j in range(1, ntm1 + 1):
            dt[j] = th[j + 1] - th[j]
        var p = zeros(np)
        var pg = genmesh1(npm1, 0.0, pl, 1.0)
        for k in range(1, npm1 + 1):
            p[k] = pg[k]
        p[np] = p[2] + pl
        var ph = zeros(np)
        var dph = zeros(np)
        for k in range(2, np + 1):
            ph[k] = 0.5 * (p[k] + p[k - 1])
            dph[k] = p[k] - p[k - 1]
        ph[1] = ph[npm1] - pl
        dph[1] = dph[npm1]
        var dp = zeros(np)
        for k in range(1, npm1 + 1):
            dp[k] = ph[k + 1] - ph[k]
        dp[np] = dp[2]
        dph[np] = dph[2]
        dp[1] = dp[npm1]
        var st = zeros(ntm1)
        for j in range(1, ntm1 + 1):
            st[j] = c_sin(t[j])
        var sth = zeros(nt)
        var cth = zeros(nt)
        for j in range(1, nt + 1):
            sth[j] = c_sin(th[j])
            cth[j] = c_cos(th[j])
        var cph = zeros(np)
        for k in range(1, np + 1):
            cph[k] = c_cos(ph[k])
        cph[1] = cph[npm1]
        cph[np] = cph[2]
        var r2 = zeros(nrm1)
        var dr_i = zeros(nrm1)
        for i in range(1, nrm1 + 1):
            r2[i] = r[i] * r[i]
            dr_i[i] = 1.0 / dr[i]
        var dt_i = zeros(ntm1)
        for j in range(1, ntm1 + 1):
            dt_i[j] = 1.0 / dt[j]
        var sth_i = zeros(nt)
        for j in range(1, nt + 1):
            sth_i[j] = 1.0 / sth[j]
        var dp_i = zeros(np)
        for k in range(1, np + 1):
            dp_i[k] = 1.0 / dp[k]
        self.nr = nr
        self.nt = nt
        self.np = np
        self.dr1 = dr[1]
        self.drn = dr[nrm1]
        self.r0 = r0
        self.r1 = r1
        self.r = r^
        self.dr = dr^
        self.rh = rh^
        self.drh = drh^
        self.r2 = r2^
        self.dr_i = dr_i^
        self.t = t^
        self.dt = dt^
        self.th = th^
        self.dth = dth^
        self.st = st^
        self.sth = sth^
        self.cth = cth^
        self.dt_i = dt_i^
        self.sth_i = sth_i^
        self.dp = dp^
        self.dph = dph^
        self.cph = cph^
        self.dp_i = dp_i^


# ---------------------------------------------------------------------------- solver
struct Solver:
    var ctx: DeviceContext[]
    var nr: Int
    var nt: Int
    var np: Int
    var n1: Int
    var n2: Int
    var n3: Int
    var N: Int
    var dr1: Float64
    var drn: Float64
    var xax: F64P
    var a: F64P
    var a_i: F64P
    var br0: F64P
    var br1: F64P
    var sum0: F64P
    var sum1: F64P
    var dph: F64P
    var x: F64P
    var r: F64P
    var p: F64P
    var ap: F64P
    var part: F64P
    var sc: F64P

    def __init__(out self, ctx: DeviceContext[], m: Mesh, a: F64P, a_i: F64P, br0: F64P, br1: F64P,
                 sum0: F64P, sum1: F64P, dph: F64P, xax: F64P, x: F64P, r: F64P, p: F64P,
                 ap: F64P, part: F64P, sc: F64P):
        self.ctx = ctx
        self.nr = m.nr
        self.nt = m.nt
        self.np = m.np
        self.n1 = m.nr - 2
        self.n2 = m.nt - 2
        self.n3 = m.np - 2
        self.N = self.n1 * self.n2 * self.n3
        self.dr1 = m.dr1
        self.drn = m.drn
        self.xax = xax
        self.a = a
        self.a_i = a_i
        self.br0 = br0
        self.br1 = br1
        self.sum0 = sum0
        self.sum1 = sum1
        self.dph = dph
        self.x = x
        self.r = r
        self.p = p
        self.ap = ap
        self.part = part
        self.sc = sc

    def g(self, n: Int) -> Int:
        return ceildiv(n, TPB)

    def unpack(self, src: F64P) raises:
        self.ctx.enqueue_function[k_unpack](
            Int32(self.n1), Int32(self.n2), Int32(self.n3), Int32(self.nr), Int32(self.nt),
            self.xax, src, grid_dim=self.g(self.N), block_dim=TPB,
        )

    def set_boundary_points(self, vmask: Float64) raises:
        self.ctx.enqueue_function[k_radial](
            Int32(self.n2), Int32(self.n3), Int32(self.nr), Int32(self.nt),
            self.xax, vmask, self.br0, self.br1, self.dr1, self.drn,
            grid_dim=self.g(self.n2 * self.n3), block_dim=TPB,
        )
        self.ctx.enqueue_function[k_polesum](
            Int32(self.nr), Int32(self.nt), Int32(self.np), self.xax, self.sum0, self.sum1,
            self.dph, 1.0 / (2.0 * Float64(pi)), grid_dim=self.g(self.nr), block_dim=TPB,
        )
        self.ctx.enqueue_function[k_poleset](
            Int32(self.nr), Int32(self.n3), Int32(self.nt), self.xax, self.sum0, self.sum1,
            grid_dim=self.g(self.nr * self.n3), block_dim=TPB,
        )

    def seam(self) raises:
        self.ctx.enqueue_function[k_seam](
            Int32(self.nr), Int32(self.nt), Int32(self.np), self.xax,
            grid_dim=self.g(self.nr * self.nt), block_dim=TPB,
        )

    def dsq(self, y: F64P) raises:
        self.ctx.enqueue_function[k_delsq](
            Int32(self.n1), Int32(self.n2), Int32(self.n3), Int32(self.nr), Int32(self.nt),
            y, self.xax, self.a, grid_dim=self.g(self.N), block_dim=TPB,
        )

    def ax(self, y: F64P, x: F64P) raises:
        self.unpack(x)
        self.set_boundary_points(0.0)
        self.seam()
        self.dsq(y)

    def prec(self, v: F64P) raises:
        self.ctx.enqueue_function[k_prec](Int32(self.N), v, self.a_i, grid_dim=self.g(self.N), block_dim=TPB)

    def dot(self, x: F64P, y: F64P, slot: Int, num: Int = -1, den: Int = -1) raises:
        """Sc[slot] = x.y; then sc[S_AB] = sc[num] / sc[den] if num >= 0."""
        self.ctx.enqueue_function[k_dotp](Int32(self.N), x, y, self.part, grid_dim=DB, block_dim=TPB)
        self.ctx.enqueue_function[k_dotf](
            self.part, self.sc, Int32(slot), Int32(num), Int32(den), grid_dim=1, block_dim=DB
        )

    def read_sc(self, hsc: F64P) raises:
        self.ctx.enqueue_copy[DType.float64](hsc, self.sc, 5)
        self.ctx.synchronize()

    def pcg(self, hsc: F64P, epscg: Float64, mut hist: List[Float64]) raises -> Tuple[Int, Float64]:
        """Cgsolve + ernorm, point-Jacobi; hist gets epsn at 0, every 10th and the last iteration."""
        var N = Int32(self.N)
        var gN = self.g(self.N)
        self.ctx.enqueue_function[k_copy](N, self.p, self.r, grid_dim=gN, block_dim=TPB)
        self.prec(self.p)
        self.dot(self.r, self.p, S_BB)
        self.ax(self.ap, self.x)
        self.ctx.enqueue_function[k_rmap](N, self.r, self.p, self.ap, grid_dim=gN, block_dim=TPB)
        self.prec(self.p)
        self.dot(self.r, self.p, S_R0)
        self.read_sc(hsc)
        var bdotb = hsc[unsafe_offset=S_BB]
        var rdotr = hsc[unsafe_offset=S_R0]
        var ncg = 0
        var epsn = sqrt(abs(rdotr / bdotb))
        hist.append(epsn)
        if epsn < epscg:
            return (ncg, epsn)
        var cur = S_R0
        while True:
            ncg += 1
            self.ax(self.ap, self.p)
            self.dot(self.p, self.ap, S_PAP, cur, S_PAP)  # alphai = rdotr / pdotap
            self.ctx.enqueue_function[k_update](
                N, self.x, self.r, self.p, self.ap, self.sc, grid_dim=gN, block_dim=TPB
            )
            self.prec(self.ap)
            var nxt = S_R1 if cur == S_R0 else S_R0
            self.dot(self.r, self.ap, nxt, nxt, cur)  # betai = rdotr / rdotr_old
            self.read_sc(hsc)
            rdotr = hsc[unsafe_offset=nxt]
            var epssq = rdotr / bdotb
            var sq = sqrt(abs(epssq))
            epsn = sq if epssq > 0.0 else (-sq if epssq < 0.0 else 0.0)
            if ncg % 10 == 0:
                hist.append(epsn)
            if epsn < epscg:
                hist.append(epsn)
                break
            self.ctx.enqueue_function[k_pupdate](
                N, self.p, self.ap, self.sc, grid_dim=gN, block_dim=TPB
            )
            cur = nxt
        return (ncg, epsn)


# ---------------------------------------------------------------------------- energies
@always_inline
def ix(i: Int, j: Int, k: Int, nr: Int, nt: Int) -> Int:
    return (i - 1) + nr * ((j - 1) + nt * (k - 1))


def magnetic_energy(phi: List[Float64], m: Mesh) -> Tuple[Float64, Float64, Float64]:
    """Getb + magnetic_energy (host, sequential, pot3d.jl's loop and operation order)."""
    var nr = m.nr
    var nt = m.nt
    var np = m.np
    # 0-based storage, 1-based (i,j,k) in the formulas
    var br = List[Float64](length=(nr - 1) * nt * np, fill=0.0)
    var bt = List[Float64](length=nr * (nt - 1) * np, fill=0.0)
    var bp = List[Float64](length=nr * nt * (np - 1), fill=0.0)

    for k in range(1, np + 1):
        for j in range(1, nt + 1):
            for i in range(1, nr):
                br[(i - 1) + (nr - 1) * ((j - 1) + nt * (k - 1))] = (phi[ix(i + 1, j, k, nr, nt)] - phi[ix(i, j, k, nr, nt)]) / m.dr[i]
    for k in range(1, np + 1):
        for j in range(1, nt):
            for i in range(1, nr + 1):
                bt[(i - 1) + nr * ((j - 1) + (nt - 1) * (k - 1))] = (phi[ix(i, j + 1, k, nr, nt)] - phi[ix(i, j, k, nr, nt)]) / (m.rh[i] * m.dt[j])
    for k in range(1, np):
        for j in range(1, nt + 1):
            for i in range(1, nr + 1):
                bp[(i - 1) + nr * ((j - 1) + nt * (k - 1))] = (phi[ix(i, j, k + 1, nr, nt)] - phi[ix(i, j, k, nr, nt)]) / ((m.rh[i] * m.sth[j]) * m.dp[k])
    var wr: Float64 = 0.0
    var wt: Float64 = 0.0
    var wp: Float64 = 0.0
    for k in range(2, np):
        for j in range(2, nt):
            for i in range(2, nr):
                var dv = ((((m.rh[i] * m.rh[i]) * m.drh[i]) * m.dth[j]) * m.sth[j]) * m.dph[k]
                var ibr = (i - 1) + (nr - 1) * ((j - 1) + nt * (k - 1))
                var brav = 0.5 * (br[ibr] + br[ibr - 1])
                var ibt = (i - 1) + nr * ((j - 1) + (nt - 1) * (k - 1))
                var btav = 0.5 * (bt[ibt] + bt[ibt - nr])
                var ibp = (i - 1) + nr * ((j - 1) + nt * (k - 1))
                var bpav = 0.5 * (bp[ibp] + bp[ibp - nr * nt])
                wr = wr + (0.5 * (brav * brav)) * dv
                wt = wt + (0.5 * (btav * btav)) * dv
                wp = wp + (0.5 * (bpav * bpav)) * dv
    return (wr, wt, wp)


def err_vs_exact(phi: List[Float64], m: Mesh) -> Float64:
    var da = 0.7853981633974483
    var cda = c_cos(da)
    var sda = c_sin(da)
    var emax: Float64 = 0.0
    var xmax: Float64 = 0.0
    for k in range(2, m.np):
        for j in range(2, m.nt):
            for i in range(2, m.nr):
                var ex = (-1.0 / (m.rh[i] * m.rh[i])) * (m.cth[j] * cda + (m.sth[j] * m.cph[k]) * sda)
                var v = phi[(i - 1) + m.nr * ((j - 1) + m.nt * (k - 1))]
                emax = max(emax, abs(v - ex))
                xmax = max(xmax, abs(ex))
    return emax / xmax


# ---------------------------------------------------------------------------- asm dump
def dump_ptx(ctx: DeviceContext[]) raises:
    _ = ctx.compile_function[k_delsq, dump_asm=StaticString("pot3d_k_delsq.ptx")]()
    _ = ctx.compile_function[k_dotp, dump_asm=StaticString("pot3d_k_dotp.ptx")]()
    _ = ctx.compile_function[k_update, dump_asm=StaticString("pot3d_k_update.ptx")]()
    _ = ctx.compile_function[k_pupdate, dump_asm=StaticString("pot3d_k_pupdate.ptx")]()
    _ = ctx.compile_function[k_polesum, dump_asm=StaticString("pot3d_k_polesum.ptx")]()
    _ = ctx.compile_function[k_radial, dump_asm=StaticString("pot3d_k_radial.ptx")]()
    _ = ctx.compile_function[k_poleset, dump_asm=StaticString("pot3d_k_poleset.ptx")]()
    print("wrote pot3d_k_*.ptx")


# ---------------------------------------------------------------------------- CPU solver
# --cpu: pot3d.jl's CPU backend.  each3 = T tasks over contiguous k ranges (Threads.@threads
# static schedule), each1 = T contiguous chunks lo = t*n/T .. (t+1)*n/T, cgdot = per-chunk
# sequential partial sums added in task order (the same chunks and order as pot3d.jl with
# -t T, so the dot products are bitwise those of `julia -t T pot3d.jl`).  sync_parallelize
# runs the T tasks on Mojo's CPU runtime and returns when all are done.
@always_inline
def clo(t: Int, n: Int, T: Int) -> Int:
    return t * n // T


struct CpuSolver:
    var nr: Int
    var nt: Int
    var np: Int
    var n1: Int
    var n2: Int
    var n3: Int
    var N: Int
    var T: Int
    var dr1: Float64
    var drn: Float64
    var xax: F64P
    var a: F64P
    var a_i: F64P
    var br0: F64P
    var br1: F64P
    var sum0: F64P
    var sum1: F64P
    var dph: F64P
    var x: F64P
    var r: F64P
    var p: F64P
    var ap: F64P
    var part: F64P
    var cctx: DeviceContext.CPU

    def __init__(out self, m: Mesh, T: Int, a: F64P, a_i: F64P, br0: F64P, br1: F64P,
                 sum0: F64P, sum1: F64P, dph: F64P, xax: F64P, x: F64P, r: F64P, p: F64P,
                 ap: F64P, part: F64P):
        self.nr = m.nr
        self.nt = m.nt
        self.np = m.np
        self.n1 = m.nr - 2
        self.n2 = m.nt - 2
        self.n3 = m.np - 2
        self.N = self.n1 * self.n2 * self.n3
        self.T = T
        self.dr1 = m.dr1
        self.drn = m.drn
        self.xax = xax
        self.a = a
        self.a_i = a_i
        self.br0 = br0
        self.br1 = br1
        self.sum0 = sum0
        self.sum1 = sum1
        self.dph = dph
        self.x = x
        self.r = r
        self.p = p
        self.ap = ap
        self.part = part
        self.cctx = DeviceContext.cpu()  # one CPU runtime context for all tasks

    def fill0(self, v: F64P, n: Int):
        var T = self.T

        def body(t: Int) {imm}:
            for q in range(clo(t, n, T), clo(t + 1, n, T)):
                v[unsafe_offset=q] = 0.0

        sync_parallelize(body, T, self.cctx)

    def unpack(self, src: F64P):
        var T = self.T
        var n1 = self.n1
        var n2 = self.n2
        var n3 = self.n3
        var nr = self.nr
        var nt = self.nt
        var xax = self.xax

        def body(t: Int) {imm}:
            for k in range(clo(t, n3, T), clo(t + 1, n3, T)):
                for j in range(n2):
                    var d = nr * ((j + 1) + nt * (k + 1)) + 1
                    var o = n1 * (j + n2 * k)
                    for i in range(n1):
                        xax[unsafe_offset=d + i] = src[unsafe_offset=o + i]

        sync_parallelize(body, T, self.cctx)

    def set_boundary_points(self, vmask: Float64):
        var T = self.T
        var n2 = self.n2
        var n3 = self.n3
        var nr = self.nr
        var nt = self.nt
        var np = self.np
        var xax = self.xax
        var br0 = self.br0
        var br1 = self.br1
        var dr1 = self.dr1
        var drn = self.drn
        var sum0 = self.sum0
        var sum1 = self.sum1
        var dph = self.dph

        def radial(t: Int) {imm}:
            for k in range(clo(t, n3, T), clo(t + 1, n3, T)):
                for j in range(n2):
                    var jk = (j + 1) + nt * (k + 1)
                    var b = nr * jk
                    xax[unsafe_offset=b] = xax[unsafe_offset=b + 1] - (vmask * br0[unsafe_offset=jk]) * dr1
                    xax[unsafe_offset=b + nr - 1] = xax[unsafe_offset=b + nr - 2] + (vmask * br1[unsafe_offset=jk]) * drn

        sync_parallelize(radial, T, self.cctx)
        var pl_i = 1.0 / (2.0 * Float64(pi))

        def polesum(t: Int) {imm}:
            for i in range(clo(t, nr, T), clo(t + 1, nr, T)):
                var s0: Float64 = 0.0
                var s1: Float64 = 0.0
                for k in range(1, np - 1):
                    var d = dph[unsafe_offset=k]
                    s0 = s0 + (xax[unsafe_offset=i + nr * (1 + nt * k)] * d) * pl_i
                    s1 = s1 + (xax[unsafe_offset=i + nr * ((nt - 2) + nt * k)] * d) * pl_i
                sum0[unsafe_offset=i] = s0
                sum1[unsafe_offset=i] = s1

        sync_parallelize(polesum, T, self.cctx)

        def poleset(t: Int) {imm}:
            for k in range(clo(t, n3, T), clo(t + 1, n3, T)):
                for i in range(nr):
                    var b = i + nr * nt * (k + 1)
                    xax[unsafe_offset=b] = 2.0 * sum0[unsafe_offset=i] - xax[unsafe_offset=b + nr]
                    xax[unsafe_offset=b + nr * (nt - 1)] = 2.0 * sum1[unsafe_offset=i] - xax[unsafe_offset=b + nr * (nt - 2)]

        sync_parallelize(poleset, T, self.cctx)

    def seam(self):
        var T = self.T
        var nr = self.nr
        var nt = self.nt
        var np = self.np
        var xax = self.xax
        var nrt = nr * nt

        def body(t: Int) {imm}:
            for j in range(clo(t, nt, T), clo(t + 1, nt, T)):
                for i in range(nr):
                    var q = i + nr * j
                    xax[unsafe_offset=q] = xax[unsafe_offset=q + nrt * (np - 2)]
                    xax[unsafe_offset=q + nrt * (np - 1)] = xax[unsafe_offset=q + nrt]

        sync_parallelize(body, T, self.cctx)

    def dsq(self, y: F64P):
        var T = self.T
        var n1 = self.n1
        var n2 = self.n2
        var n3 = self.n3
        var nr = self.nr
        var nt = self.nt
        var xax = self.xax
        var a = self.a
        var n = self.N
        var nrt = nr * nt

        def body(t: Int) {imm}:
            for k in range(clo(t, n3, T), clo(t + 1, n3, T)):
                for j in range(n2):
                    var c0 = 1 + nr * (j + 1) + nrt * (k + 1)
                    var u0 = n1 * (j + n2 * k)
                    for i in range(n1):
                        var c = c0 + i
                        var u = u0 + i
                        var s = a[unsafe_offset=u] * xax[unsafe_offset=c - nrt]
                        s = s + a[unsafe_offset=u + n] * xax[unsafe_offset=c - nr]
                        s = s + a[unsafe_offset=u + 2 * n] * xax[unsafe_offset=c - 1]
                        s = s + a[unsafe_offset=u + 3 * n] * xax[unsafe_offset=c]
                        s = s + a[unsafe_offset=u + 4 * n] * xax[unsafe_offset=c + 1]
                        s = s + a[unsafe_offset=u + 5 * n] * xax[unsafe_offset=c + nr]
                        s = s + a[unsafe_offset=u + 6 * n] * xax[unsafe_offset=c + nrt]
                        y[unsafe_offset=u] = s

        sync_parallelize(body, T, self.cctx)

    def ax(self, y: F64P, x: F64P):
        self.unpack(x)
        self.set_boundary_points(0.0)
        self.seam()
        self.dsq(y)

    def copy(self, y: F64P, x: F64P):
        var T = self.T
        var n = self.N

        def body(t: Int) {imm}:
            for q in range(clo(t, n, T), clo(t + 1, n, T)):
                y[unsafe_offset=q] = x[unsafe_offset=q]

        sync_parallelize(body, T, self.cctx)

    def neg(self, y: F64P):
        var T = self.T
        var n = self.N

        def body(t: Int) {imm}:
            for q in range(clo(t, n, T), clo(t + 1, n, T)):
                y[unsafe_offset=q] = -y[unsafe_offset=q]

        sync_parallelize(body, T, self.cctx)

    def prec(self, v: F64P):
        var T = self.T
        var n = self.N
        var a_i = self.a_i

        def body(t: Int) {imm}:
            for q in range(clo(t, n, T), clo(t + 1, n, T)):
                v[unsafe_offset=q] = a_i[unsafe_offset=q] * v[unsafe_offset=q]

        sync_parallelize(body, T, self.cctx)

    def rmap(self):
        var T = self.T
        var n = self.N
        var r = self.r
        var p = self.p
        var ap = self.ap

        def body(t: Int) {imm}:
            for q in range(clo(t, n, T), clo(t + 1, n, T)):
                var v = r[unsafe_offset=q] - ap[unsafe_offset=q]
                r[unsafe_offset=q] = v
                p[unsafe_offset=q] = v

        sync_parallelize(body, T, self.cctx)

    def update(self, alphai: Float64):
        var T = self.T
        var n = self.N
        var x = self.x
        var r = self.r
        var p = self.p
        var ap = self.ap

        def body(t: Int) {imm}:
            for q in range(clo(t, n, T), clo(t + 1, n, T)):
                x[unsafe_offset=q] = x[unsafe_offset=q] + alphai * p[unsafe_offset=q]
                var v = r[unsafe_offset=q] - alphai * ap[unsafe_offset=q]
                r[unsafe_offset=q] = v
                ap[unsafe_offset=q] = v

        sync_parallelize(body, T, self.cctx)

    def pupdate(self, betai: Float64):
        var T = self.T
        var n = self.N
        var p = self.p
        var ap = self.ap

        def body(t: Int) {imm}:
            for q in range(clo(t, n, T), clo(t + 1, n, T)):
                p[unsafe_offset=q] = betai * p[unsafe_offset=q] + ap[unsafe_offset=q]

        sync_parallelize(body, T, self.cctx)

    def dot(self, x: F64P, y: F64P) -> Float64:
        var T = self.T
        var n = self.N
        var part = self.part

        def body(t: Int) {imm}:
            var s: Float64 = 0.0
            for q in range(clo(t, n, T), clo(t + 1, n, T)):
                s = s + x[unsafe_offset=q] * y[unsafe_offset=q]
            part[unsafe_offset=t] = s

        sync_parallelize(body, T, self.cctx)
        var tot: Float64 = 0.0
        for t in range(T):
            tot = tot + part[unsafe_offset=t]
        return tot

    def pcg(self, epscg: Float64, mut hist: List[Float64]) -> Tuple[Int, Float64]:
        """Cgsolve + ernorm, exactly pot3d.jl's pcg! on the CPU backend."""
        self.copy(self.p, self.r)
        self.prec(self.p)
        var bdotb = self.dot(self.r, self.p)
        self.ax(self.ap, self.x)
        self.rmap()
        self.prec(self.p)
        var rdotr = self.dot(self.r, self.p)
        var ncg = 0
        var epsn = sqrt(abs(rdotr / bdotb))
        hist.append(epsn)
        if epsn < epscg:
            return (ncg, epsn)
        while True:
            ncg += 1
            self.ax(self.ap, self.p)
            var pdotap = self.dot(self.p, self.ap)
            var alphai = rdotr / pdotap
            self.update(alphai)
            self.prec(self.ap)
            var rdotr_old = rdotr
            rdotr = self.dot(self.r, self.ap)
            var epssq = rdotr / bdotb
            var sq = sqrt(abs(epssq))
            epsn = sq if epssq > 0.0 else (-sq if epssq < 0.0 else 0.0)
            if ncg % 10 == 0:
                hist.append(epsn)
            if epsn < epscg:
                hist.append(epsn)
                break
            var betai = rdotr / rdotr_old
            self.pupdate(betai)
        return (ncg, epsn)

    def potfld(self, mut hist: List[Float64]) -> Tuple[Int, Float64, Float64]:
        """Returns (ncg, epsn, pcg seconds)."""
        self.fill0(self.xax, self.nr * self.nt * self.np)
        self.fill0(self.x, self.N)
        self.set_boundary_points(1.0)
        self.seam()
        self.dsq(self.r)
        self.neg(self.r)
        var tp0 = perf_counter()
        var res = self.pcg(1.0e-9, hist)
        var tp1 = perf_counter()
        self.unpack(self.x)
        self.set_boundary_points(1.0)
        self.seam()
        return (res[0], res[1], tp1 - tp0)


# ---------------------------------------------------------------------------- Fortran comparison
def compare_fortran(label: String, fref: String, phi: List[Float64], m: Mesh, ncg: Int,
                    hist: List[Float64], w: Tuple[Float64, Float64, Float64]) raises:
    """As pot3d.jl --fref: phi vs phi_solved.h5 (raw), residual history and energies vs pot3d.out."""
    var nr = m.nr
    var nt = m.nt
    var np = m.np
    var raw: List[UInt8]
    with open(fref + "/phi_solved.h5", "r") as f:
        raw = f.read_bytes()
    var pf = raw.unsafe_ptr().unsafe_bitcast[Float64]()
    var dmax: Float64 = 0.0
    var fmax: Float64 = 0.0
    for k in range(2, np):
        for j in range(2, nt):
            for i in range(2, nr):
                var q = ix(i, j, k, nr, nt)
                var v = pf[unsafe_offset=2 + q]  # 16-byte header: nd, nr, nt, np (int32)
                dmax = max(dmax, abs(phi[q] - v))
                fmax = max(fmax, abs(v))
    var txt: String
    with open(fref + "/pot3d.out", "r") as f:
        txt = f.read()
    var fit = List[Int]()
    var fres = List[Float64]()
    var fW = List[Float64]()  # Br, Bt, Bp, total
    var fiters = -1
    for line in txt.splitlines():
        var tok = line.split()
        if len(tok) == 0:
            continue
        if String(tok[0]) == "Iteration:" and len(tok) >= 4:
            fit.append(atol(String(tok[1])))
            fres.append(atof(String(tok[3])))
        elif String(tok[0]) == "Energy" or (String(tok[0]) == "Magnetic" and len(tok) >= 4 and String(tok[1]) == "energy" and String(tok[2]) == "="):
            fW.append(atof(String(tok[len(tok) - 1])))
        elif String(tok[0]) == "Number" and len(tok) >= 5 and String(tok[2]) == "iterations":
            fiters = atol(String(tok[4]))
    # our history: iteration 0, every 10th, the last iteration
    var npts = 0
    var maxrel: Float64 = 0.0
    for q in range(len(hist)):
        var it = 0 if q == 0 else (ncg if q == len(hist) - 1 else 10 * q)
        for z in range(len(fit)):
            if fit[z] == it:
                maxrel = max(maxrel, abs(hist[q] - fres[z]) / abs(fres[z]))
                npts += 1
                break
    var line = String("compare_fortran ") + label + " max_rel_phi=" + String(dmax / fmax)
    line += " history_points=" + String(npts) + " max_rel_resid_hist=" + String(maxrel)
    line += " fortran_iters=" + String(fiters)
    if len(fW) >= 4:
        var W = (w[0] + w[1]) + w[2]
        line += " rel_dWr=" + String(abs(w[0] - fW[0]) / fW[0]) + " rel_dWt=" + String(abs(w[1] - fW[1]) / fW[1])
        line += " rel_dWp=" + String(abs(w[2] - fW[2]) / fW[2]) + " rel_dW=" + String(abs(W - fW[3]) / fW[3])
    print(line)


# ---------------------------------------------------------------------------- main
def main() raises:
    comptime assert has_accelerator(), "pot3d_mojo needs a GPU"
    var args = argv()
    var cpu = False
    var T = 8
    var fref = String("")
    var label = String("")
    var pos = List[Int]()
    var q = 1
    while q < len(args):
        var a = String(args[q])
        if a == "--asm":
            var ctx0 = DeviceContext()
            dump_ptx(ctx0)
            return
        elif a == "--cpu":
            cpu = True
        elif a == "--threads":
            q += 1
            T = atol(args[q])
        elif a == "--fref":
            q += 1
            fref = String(args[q])
        elif a == "--label":
            q += 1
            label = String(args[q])
        else:
            pos.append(atol(a))
        q += 1
    if len(pos) < 3:
        print("usage: pot3d_mojo [--cpu [--threads T]] [--fref DIR] [--label CASE] NR NT NP [REPS] | pot3d_mojo --asm")
        return
    var nr = pos[0]
    var nt = pos[1]
    var np = pos[2]
    var reps = pos[3] if len(pos) > 3 else 1
    var m = Mesh(nr, nt, np)
    var n1 = nr - 2
    var n2 = nt - 2
    var n3 = np - 2
    var N = n1 * n2 * n3
    var NA = nr * nt * np
    var dims = String(nr) + "x" + String(nt) + "x" + String(np)
    if label == "":
        label = dims
    var da = 0.7853981633974483
    var cda = c_cos(da)
    var sda = c_sin(da)

    # host: load_matrix_pot3d_solve, load_preconditioner (ifprec=1, Float32-rounded 1/a4),
    # set_validation_flux
    var ha = List[Float64](length=7 * N, fill=0.0)
    var hai = List[Float64](length=N, fill=0.0)
    for k in range(2, np):
        for j in range(2, nt):
            for i in range(2, nr):
                var a1 = (((-m.drh[i]) * m.dth[j]) * m.sth_i[j]) * m.dp_i[k - 1]
                var a2 = (((-m.drh[i]) * m.dph[k]) * m.st[j - 1]) * m.dt_i[j - 1]
                var a3 = ((((-m.sth[j]) * m.dth[j]) * m.dph[k]) * m.r2[i - 1]) * m.dr_i[i - 1]
                var a5 = ((((-m.sth[j]) * m.dth[j]) * m.dph[k]) * m.r2[i]) * m.dr_i[i]
                var a6 = (((-m.drh[i]) * m.dph[k]) * m.st[j]) * m.dt_i[j]
                var a7 = (((-m.drh[i]) * m.dth[j]) * m.sth_i[j]) * m.dp_i[k]
                var a4 = -(((((a1 + a2) + a3) + a5) + a6) + a7)
                var t = (i - 2) + n1 * ((j - 2) + n2 * (k - 2))
                ha[t] = a1
                ha[t + N] = a2
                ha[t + 2 * N] = a3
                ha[t + 3 * N] = a4
                ha[t + 4 * N] = a5
                ha[t + 5 * N] = a6
                ha[t + 6 * N] = a7
                hai[t] = Float64(Float32(1.0 / a4))
    var hbr0 = List[Float64](length=nt * np, fill=0.0)
    var hbr1 = List[Float64](length=nt * np, fill=0.0)
    var f0 = 2.0 / ((m.r0 * m.r0) * m.r0)
    var f1 = 2.0 / ((m.r1 * m.r1) * m.r1)
    for k in range(1, np + 1):
        for j in range(1, nt + 1):
            var b = m.cth[j] * cda + (m.sth[j] * m.cph[k]) * sda
            hbr0[(j - 1) + nt * (k - 1)] = f0 * b
            hbr1[(j - 1) + nt * (k - 1)] = f1 * b
    var hdph = List[Float64](length=np, fill=0.0)
    for k in range(1, np + 1):
        hdph[k - 1] = m.dph[k]

    var best = 1.0e30
    var best_pcg = 1.0e30
    var first = 0.0
    var ncg = 0
    var epsn = 0.0
    var hist = List[Float64]()
    var phi = List[Float64](length=NA, fill=0.0)
    var tag = String("mojo gpu")

    if cpu:
        tag = String("mojo cpu threads=") + String(T)
        var hxax = List[Float64](length=NA, fill=0.0)
        var hs0 = List[Float64](length=nr, fill=0.0)
        var hs1 = List[Float64](length=nr, fill=0.0)
        var hx = List[Float64](length=N, fill=0.0)
        var hr = List[Float64](length=N, fill=0.0)
        var hp = List[Float64](length=N, fill=0.0)
        var hap = List[Float64](length=N, fill=0.0)
        var hpart = List[Float64](length=T, fill=0.0)
        var c = CpuSolver(
            m, T,
            ha.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](), hai.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](),
            hbr0.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](), hbr1.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](),
            hs0.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](), hs1.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](),
            hdph.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](), hxax.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](),
            hx.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](), hr.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](),
            hp.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](), hap.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](),
            hpart.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](),
        )
        for rep in range(reps):
            hist = List[Float64]()
            var t0 = perf_counter()
            var res = c.potfld(hist)
            var t1 = perf_counter()
            ncg = res[0]
            epsn = res[1]
            if rep == 0:
                first = t1 - t0
            best = min(best, t1 - t0)
            best_pcg = min(best_pcg, res[2])
        for z in range(NA):
            phi[z] = hxax[z]
        # the solver holds raw pointers into these lists: keep them alive until here (Mojo
        # destroys a value after its last use)
        _ = ha^
        _ = hai^
        _ = hbr0^
        _ = hbr1^
        _ = hdph^
        _ = hxax^
        _ = hs0^
        _ = hs1^
        _ = hx^
        _ = hr^
        _ = hp^
        _ = hap^
        _ = hpart^
    else:
        var ctx = DeviceContext()
        var ab = ctx.enqueue_create_buffer[DType.float64](7 * N)
        var aib = ctx.enqueue_create_buffer[DType.float64](N)
        var br0b = ctx.enqueue_create_buffer[DType.float64](nt * np)
        var br1b = ctx.enqueue_create_buffer[DType.float64](nt * np)
        var s0b = ctx.enqueue_create_buffer[DType.float64](nr)
        var s1b = ctx.enqueue_create_buffer[DType.float64](nr)
        var dphb = ctx.enqueue_create_buffer[DType.float64](np)
        var xaxb = ctx.enqueue_create_buffer[DType.float64](NA)
        var xb = ctx.enqueue_create_buffer[DType.float64](N)
        var rb = ctx.enqueue_create_buffer[DType.float64](N)
        var pb = ctx.enqueue_create_buffer[DType.float64](N)
        var apb = ctx.enqueue_create_buffer[DType.float64](N)
        var partb = ctx.enqueue_create_buffer[DType.float64](DB)
        var scb = ctx.enqueue_create_buffer[DType.float64](5)
        var hscb = ctx.enqueue_create_host_buffer[DType.float64](5)
        ctx.synchronize()
        with ab.map_to_host() as h:
            for z in range(7 * N):
                h[z] = ha[z]
        with aib.map_to_host() as h:
            for z in range(N):
                h[z] = hai[z]
        with br0b.map_to_host() as h:
            for z in range(nt * np):
                h[z] = hbr0[z]
        with br1b.map_to_host() as h:
            for z in range(nt * np):
                h[z] = hbr1[z]
        with dphb.map_to_host() as h:
            for z in range(np):
                h[z] = hdph[z]
        ctx.synchronize()
        var s = Solver(
            ctx, m,
            ab.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](), aib.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](),
            br0b.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](), br1b.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](),
            s0b.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](), s1b.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](),
            dphb.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](), xaxb.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](),
            xb.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](), rb.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](),
            pb.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](), apb.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](),
            partb.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](), scb.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin](),
        )
        var hsc: F64P = hscb.unsafe_ptr().unsafe_origin_cast[MutUntrackedOrigin]()
        var gN = ceildiv(N, TPB)
        for rep in range(reps):
            hist = List[Float64]()
            ctx.synchronize()
            var t0 = perf_counter()
            # potfld
            xaxb.enqueue_fill(0.0)
            xb.enqueue_fill(0.0)
            s.set_boundary_points(1.0)
            s.seam()
            s.dsq(s.r)
            ctx.enqueue_function[k_neg](Int32(N), s.r, grid_dim=gN, block_dim=TPB)
            ctx.synchronize()
            var tp0 = perf_counter()
            var res = s.pcg(hsc, 1.0e-9, hist)
            var tp1 = perf_counter()
            s.unpack(s.x)
            s.set_boundary_points(1.0)
            s.seam()
            ctx.synchronize()
            var t1 = perf_counter()
            ncg = res[0]
            epsn = res[1]
            if rep == 0:
                first = t1 - t0
            best = min(best, t1 - t0)
            best_pcg = min(best_pcg, tp1 - tp0)
        with xaxb.map_to_host() as hx:
            for z in range(NA):
                phi[z] = hx[z]

    var w = magnetic_energy(phi, m)
    var err = err_vs_exact(phi, m)
    var W = (w[0] + w[1]) + w[2]
    print(
        tag, label, dims,
        "iters=" + String(ncg), "resid=" + String(epsn),
        "Wr=" + String(w[0]), "Wt=" + String(w[1]), "Wp=" + String(w[2]), "W=" + String(W),
        "solve_s=" + String(best), "pcg_s=" + String(best_pcg), "first_s=" + String(first),
        "per_iter_ms=" + String(1.0e3 * best / Float64(max(ncg, 1))),
        "err_vs_exact=" + String(err), "reps=" + String(reps),
    )
    if fref != "":
        compare_fortran(label, fref, phi, m, ncg, hist, w)
    var hs = String("hist")
    for z in range(len(hist)):
        hs += " " + String(hist[z])
    print(hs)
