# tn_chain_expect.py: expectation values on wide 1D circuits with the cuTensorNet
# state API (NetworkState), exact contraction (TNConfig) and MPS (MPSConfig).
#   python tn_chain_expect.py wide  20,24,32,64,128,256 DEPTH REPS out.json
#       <Z_0> and the mean magnetization of qcommon.random_layers, TN vs MPS
#       (exact bond extent) vs cuStateVec where the state vector fits;
#   python tn_chain_expect.py chi   24 DEPTH REPS out.json 4,8,16,32,64
#       MPS truncation error against the exact state vector.
import sys, os, time, json
import numpy as np, cupy as cp
from cuquantum.tensornet.experimental import NetworkState, NetworkOperator, TNConfig, MPSConfig
sys.path.insert(0, os.path.dirname(__file__))
from qcommon import CuSV, random_layers, X, mem_available_bytes, dump

mode = sys.argv[1]
nlist = [int(x) for x in sys.argv[2].split(",")]
depth, reps, out = int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
chis = [int(x) for x in sys.argv[6].split(",")] if len(sys.argv) > 6 else []
DT = "complex128"


def make_state(n, gates, config):  # [ns]
    st = NetworkState([2] * n, dtype=DT, config=config)
    Xd = cp.asarray(X)
    for g in gates:
        if g[0] == "u":
            st.apply_tensor_operator((g[1],), cp.asarray(g[2]), unitary=True)
        else:   # CX as a controlled X: control mode g[1], target mode g[2]
            st.apply_tensor_operator((g[2],), Xd, control_modes=(g[1],),
                                     control_values=(1,), unitary=True)
    return st


def observables(n):
    z0 = "Z" + "I" * (n - 1)
    mz = {"I" * i + "Z" + "I" * (n - 1 - i): 1.0 / n for i in range(n)}
    return (NetworkOperator.from_pauli_strings(z0, dtype=DT),
            NetworkOperator.from_pauli_strings(mz, dtype=DT))  # [/ns]


def timed_expect(n, gates, config, ops, reps):
    out = {}
    t0 = time.perf_counter()
    st = make_state(n, gates, config)
    out["t_build"] = time.perf_counter() - t0
    for name, op in zip(("z0", "mz"), ops):
        ts = []
        for r in range(reps + 1):
            t0 = time.perf_counter()
            v = st.compute_expectation(op)
            v = complex(v); dt = time.perf_counter() - t0
            if r: ts.append(dt)
            else: out["t_first_" + name] = dt
        out[name] = v.real; out["t_" + name] = min(ts); out["t_" + name + "_med"] = float(np.median(ts))
    if isinstance(config, MPSConfig):
        t0 = time.perf_counter()
        mps = st.compute_output_state()
        out["t_mps_state"] = time.perf_counter() - t0
        out["bond_extents"] = [int(t.shape[-1]) for t in mps[:-1]]
    st.free()
    return out


def sv_reference(n, gates):
    if n > 28 or 16 * 2 ** n * 3 > mem_available_bytes() - 6 * 2 ** 30:
        return None      # stay below ~20 GB on the shared machine (n = 28: 4 GiB)
    s = CuSV(n, np.complex128)
    cp.cuda.Device().synchronize(); t0 = time.perf_counter()
    s.run(gates); cp.cuda.Device().synchronize(); t = time.perf_counter() - t0
    r = dict(t_sv=t, z0=s.expect_z([0]), mz=float(np.mean([s.expect_z([i]) for i in range(n)])))
    s.close(); del s; cp.get_default_memory_pool().free_all_blocks()
    return r


res = {"mode": mode, "depth": depth, "runs": []}
for n in nlist:
    _, gates = random_layers(n, depth, seed=11)
    ops = observables(n)
    ref = sv_reference(n, gates)
    if mode == "wide":
        # A CX brickwork of depth D puts at most ceil(D/2) CX gates across any bond, so the
        # exact bond extent is <= 2^ceil(D/2); the default MPSConfig() refuses n >= 22 because
        # it bounds the extents by 2^min(left, right) > 1024 without looking at the gates.
        chi_exact = 2 ** ((depth + 1) // 2)
        for label, cfg in (("tn", TNConfig()), ("mps", MPSConfig(max_extent=chi_exact))):
            r = timed_expect(n, gates, cfg, ops, reps)
            r.update(n=n, method=label, depth=depth)
            if ref:
                r.update(sv=ref, err_z0=abs(r["z0"] - ref["z0"]), err_mz=abs(r["mz"] - ref["mz"]))
            res["runs"].append(r); print(json.dumps({k: v for k, v in r.items() if k != "bond_extents"}), flush=True)
    else:
        for chi in chis:
            r = timed_expect(n, gates, MPSConfig(max_extent=chi), ops, reps)
            r.update(n=n, method="mps", chi=chi, depth=depth)
            if ref:
                r.update(sv=ref, err_z0=abs(r["z0"] - ref["z0"]), err_mz=abs(r["mz"] - ref["mz"]))
            res["runs"].append(r); print(json.dumps({k: v for k, v in r.items() if k != "bond_extents"}), flush=True)
    dump(out, res)
dump(out, res)
