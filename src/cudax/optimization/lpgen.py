# lpgen.py: generators for the LP / MILP experiments of the CUDA-X optimization section.
# Every problem is returned in one neutral form (CSR matrix, row bounds, column bounds,
# objective, integrality) and handed to cuOpt (DataModel) or HiGHS (HighsLp) by the helpers below.
import numpy as np

INF = np.inf


class Problem:
    def __init__(self, name, c, vals, idx, ptr, rlo, rhi, clo, chi, integer=None):
        self.name, self.c = name, np.asarray(c, float)
        self.vals, self.idx, self.ptr = (np.asarray(vals, float), np.asarray(idx, np.int32),
                                         np.asarray(ptr, np.int32))
        self.rlo, self.rhi = np.asarray(rlo, float), np.asarray(rhi, float)
        self.clo, self.chi = np.asarray(clo, float), np.asarray(chi, float)
        self.integer = integer  # bool array or None

    @property
    def m(self): return len(self.rlo)
    @property
    def n(self): return len(self.c)
    @property
    def nnz(self): return len(self.vals)


def transportation(ns, nd, seed=1):
    """ns sources, nd sinks in the unit square; cost = Euclidean distance; supply 10 % above demand."""
    rng = np.random.default_rng(seed)
    ps, pd = rng.random((ns, 2)), rng.random((nd, 2))
    cost = np.sqrt(((ps[:, None, :] - pd[None, :, :]) ** 2).sum(-1)).ravel()   # x[i,j] at i*nd+j
    dem = rng.integers(10, 101, nd).astype(float)
    w = rng.random(ns); sup = np.ceil(1.1 * dem.sum() * w / w.sum())
    n = ns * nd
    # rows 0..ns-1: sum_j x_ij <= s_i ; rows ns..ns+nd-1: sum_i x_ij >= d_j
    idx_s = np.arange(n, dtype=np.int32)
    idx_d = (np.arange(ns, dtype=np.int32)[None, :] * nd + np.arange(nd, dtype=np.int32)[:, None]).ravel()
    idx = np.concatenate([idx_s, idx_d])
    ptr = np.concatenate([np.arange(ns + 1) * nd, ns * nd + np.arange(1, nd + 1) * ns]).astype(np.int32)
    vals = np.ones(2 * n)
    rlo = np.concatenate([np.full(ns, -INF), dem]); rhi = np.concatenate([sup, np.full(nd, INF)])
    return Problem(f"transp_{ns}x{nd}", cost, vals, idx, ptr, rlo, rhi, np.zeros(n), np.full(n, INF))


def packing(n, k=6, seed=1):
    """Random sparse packing LP: max p'x, Ax <= b, 0 <= x <= 1 (written as min -p'x); m = n/2 rows,
    k nonzeros per column in random rows, b = 1/4 of the row sums."""
    rng = np.random.default_rng(seed)
    m = n // 2
    import scipy.sparse as sp
    rows = rng.integers(0, m, n * k); cols = np.repeat(np.arange(n), k)
    A = sp.csr_matrix((rng.uniform(0.1, 1.0, n * k), (rows, cols)), shape=(m, n))
    A.sum_duplicates(); A.sort_indices()
    v, cidx, ptr = A.data, A.indices, A.indptr
    r = np.repeat(np.arange(m), np.diff(ptr))
    b = 0.25 * np.bincount(r, weights=v, minlength=m)
    b[b == 0] = 1.0
    p = rng.uniform(1.0, 2.0, n)
    return Problem(f"pack_{n}", -p, v, cidx, ptr, np.full(m, -INF), b, np.zeros(n), np.ones(n))


def facility_location(nf, nc, seed=1):
    """Capacitated facility location: open y_f (binary, cost F_f, capacity C_f), serve customer c's
    demand from open facilities; x_fc = fraction of c served by f.
    min sum F y + sum d_c dist_fc x_fc ; sum_f x_fc = 1 ; sum_c d_c x_fc <= C_f y_f ; x_fc <= y_f."""
    rng = np.random.default_rng(seed)
    pf, pc = rng.random((nf, 2)), rng.random((nc, 2))
    d = rng.integers(5, 36, nc).astype(float)
    raw = rng.integers(10, 161, nf).astype(float)
    cap = np.ceil(raw * 2.5 * d.sum() / raw.sum())             # total capacity = 2.5 x demand
    fix = np.round(rng.uniform(0.5, 1.5, nf) * np.sqrt(cap / cap.mean()) * 30.0 * nc / nf)
    dist = np.sqrt(((pf[:, None, :] - pc[None, :, :]) ** 2).sum(-1))
    nx = nf * nc; n = nx + nf                                  # x[f,c] at f*nc+c, y[f] at nx+f
    c = np.concatenate([(dist * d[None, :] * 10.0).ravel(), fix])
    vals, idx, ptr, rlo, rhi = [], [], [0], [], []
    for cc in range(nc):                                       # assignment rows
        idx.append(np.arange(nf) * nc + cc); vals.append(np.ones(nf)); ptr.append(ptr[-1] + nf)
        rlo.append(1.0); rhi.append(1.0)
    for f in range(nf):                                        # capacity rows
        idx.append(np.concatenate([f * nc + np.arange(nc), [nx + f]]))
        vals.append(np.concatenate([d, [-cap[f]]])); ptr.append(ptr[-1] + nc + 1)
        rlo.append(-INF); rhi.append(0.0)
    # strong linking x_fc <= y_f
    ff = np.repeat(np.arange(nf), nc); cc = np.tile(np.arange(nc), nf)
    li = np.stack([ff * nc + cc, nx + ff], 1)
    idx.append(li.ravel()); vals.append(np.tile([1.0, -1.0], nx))
    ptr.extend(list(ptr[-1] + 2 * np.arange(1, nx + 1)))
    rlo.extend([-INF] * nx); rhi.extend([0.0] * nx)
    integer = np.zeros(n, bool); integer[nx:] = True
    chi = np.ones(n)
    return Problem(f"cfl_{nf}x{nc}", c, np.concatenate(vals), np.concatenate(idx), np.array(ptr),
                   np.array(rlo), np.array(rhi), np.zeros(n), chi, integer)


# ---------------------------------------------------------------- solver adapters
def to_cuopt(P):
    from cuopt.linear_programming.data_model import DataModel
    dm = DataModel()
    dm.set_csr_constraint_matrix(P.vals, P.idx, P.ptr)
    dm.set_constraint_lower_bounds(P.rlo); dm.set_constraint_upper_bounds(P.rhi)
    dm.set_objective_coefficients(P.c)
    dm.set_variable_lower_bounds(P.clo); dm.set_variable_upper_bounds(P.chi)
    if P.integer is not None:
        dm.set_variable_types(np.where(P.integer, "I", "C"))
    return dm


def to_highs(P, h):
    import highspy
    lp = highspy.HighsLp()
    lp.num_col_, lp.num_row_ = P.n, P.m
    lp.col_cost_, lp.col_lower_, lp.col_upper_ = P.c, P.clo, P.chi
    lp.row_lower_, lp.row_upper_ = P.rlo, P.rhi
    lp.a_matrix_.format_ = highspy.MatrixFormat.kRowwise
    lp.a_matrix_.num_col_, lp.a_matrix_.num_row_ = P.n, P.m
    lp.a_matrix_.start_, lp.a_matrix_.index_, lp.a_matrix_.value_ = P.ptr, P.idx, P.vals
    if P.integer is not None:
        lp.integrality_ = [highspy.HighsVarType.kInteger if b else highspy.HighsVarType.kContinuous
                           for b in P.integer]
    h.passModel(lp)


def make(spec):
    kind, *a = spec.split(":")
    a = [int(x) for x in a]
    return {"transp": transportation, "pack": packing, "cfl": facility_location}[kind](*a)
