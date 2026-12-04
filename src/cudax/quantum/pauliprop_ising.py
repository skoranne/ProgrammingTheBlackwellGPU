# pauliprop_ising.py: Pauli propagation (cuPauliProp) of <Z_mid> through a kicked
# Ising circuit on a chain: per step RX(theta) on every qubit, then RZZ(-pi/2) on
# every bond.  The observable is propagated in the Heisenberg picture with
# coefficient truncation and checked against a cuStateVec state vector (for a bulk
# qubit the light cone makes <Z_mid> independent of n once n > 2*steps + 1).
#   python pauliprop_ising.py N STEPS THETA CUTOFFS REPS out.json
#   e.g.  python pauliprop_ising.py 100 2,4,6,8,10 0.6 0,1e-4,1e-3 3 pp.json
import sys, os, time, json
import numpy as np, cupy as cp
from cuquantum.pauliprop.experimental import (LibraryHandle, PauliExpansion, PauliRotationGate,
                                              Truncation, get_num_packed_integers)
sys.path.insert(0, os.path.dirname(__file__))
from qcommon import CuSV, rx, mem_available_bytes, dump

nbig = int(sys.argv[1])
steplist = [int(x) for x in sys.argv[2].split(",")]
theta = float(sys.argv[3])
cutoffs = [float(x) for x in sys.argv[4].split(",")]
reps, out = int(sys.argv[5]), sys.argv[6]
TMAX = float(os.environ.get("PP_TMAX", "60"))
EXACT_MAX = int(os.environ.get("PP_EXACT_MAX", "8"))   # no truncation: memory grows ~6x per step
PHI = -np.pi / 2


def circuit(n, steps):
    """gate list in circuit order: ('x', q) and ('zz', i, i+1)."""
    g = []
    for s in range(steps):
        g += [("x", q) for q in range(n)]
        g += [("zz", i, i + 1) for i in range(0, n - 1, 2)] + [("zz", i, i + 1) for i in range(1, n - 1, 2)]
    return g


def sv_value(n, steps, mid):
    s = CuSV(n, np.complex128)
    rzz = np.diag(np.exp(-0.5j * PHI * np.array([1, -1, -1, 1])))
    for g in circuit(n, steps):
        if g[0] == "x": s.apply(rx(theta), [g[1]])
        else: s.apply(rzz, [g[1], g[2]])
    v = s.expect_z([mid]); s.close(); return v


def propagate(h, n, steps, mid, cutoff, adjoint):  # [pp]
    npk = get_num_packed_integers(n)
    xz = cp.zeros((1, 2 * npk), dtype=cp.uint64)        # X bits, then Z bits
    xz[0, npk + mid // 64] = np.uint64(1) << np.uint64(mid % 64)
    coef = cp.ones(1, dtype=cp.float64)
    O = PauliExpansion(h, n, 1, xz, coef)
    trunc = Truncation(pauli_coeff_cutoff=cutoff) if cutoff > 0 else None
    gates = [PauliRotationGate(theta, "X", [g[1]]) if g[0] == "x"
             else PauliRotationGate(PHI, "ZZ", [g[1], g[2]]) for g in circuit(n, steps)]
    maxterms = 1
    for G in reversed(gates):            # Heisenberg picture: last gate first
        O = O.apply_gate(G, truncation=trunc, adjoint=adjoint)
        maxterms = max(maxterms, O.num_terms)
    sig, ex = O.trace_with_zero_state()   # <0|O|0> = sig * 2^ex
    return float(np.real(sig) * 2.0 ** ex), O.num_terms, maxterms  # [/pp]


h = LibraryHandle()
res = {"n": nbig, "theta": theta, "phi": PHI, "runs": [], "check": []}
dead = set()
for steps in steplist:
    # reference: state vector on the smallest chain that holds the light cone of Z_mid
    nref = min(2 * steps + 3, 25)
    t0 = time.perf_counter(); ref = sv_value(nref, steps, nref // 2); tsv = time.perf_counter() - t0
    if steps == steplist[0]:   # gate-convention check (adjoint flag)
        chk = {a: propagate(h, nref, steps, nref // 2, 0.0, a)[0] for a in (False, True)}
        res["check"] = dict(n=nref, steps=steps, sv=ref, adjoint_false=chk[False], adjoint_true=chk[True])
        print(json.dumps(res["check"]), flush=True)
    for c in cutoffs:
        if c in dead or (c == 0 and steps > EXACT_MAX):
            continue
        ts = []
        for r in range(reps + 1):
            cp.cuda.Device().synchronize(); t0 = time.perf_counter()
            val, nterms, maxterms = propagate(h, nbig, steps, nbig // 2, c, False)
            cp.cuda.Device().synchronize(); dt = time.perf_counter() - t0
            if r: ts.append(dt)
            if dt > TMAX: break
        rec = dict(n=nbig, steps=steps, cutoff=c, value=val, final_terms=nterms, max_terms=maxterms,
                   tmin=min(ts) if ts else dt, tmed=float(np.median(ts)) if ts else dt,
                   n_ref=nref, sv=ref, t_sv=tsv, err=abs(val - ref))
        if dt > TMAX: dead.add(c)
        res["runs"].append(rec); print(json.dumps(rec), flush=True)
    dump(out, res)
dump(out, res)
