# tn_grid_amplitude.py: amplitude <x|C|0> of a random grid circuit by cuTensorNet
# contraction (Network API: path finding, slicing, contraction), checked against
# the cuStateVec state vector where it fits, and against NumPy einsum on the Arm
# CPU (tensordot along the same contraction path) where that finishes quickly.
#   python tn_grid_amplitude.py 4x4,5x5,6x6,7x7 8,12,16 REPS out.json
import sys, os, time, json
import numpy as np, cupy as cp
from cuquantum.tensornet import Network, NetworkOptions
sys.path.insert(0, os.path.dirname(__file__))
from qcommon import CuSV, mem_available_bytes, dump

grids = [tuple(int(v) for v in g.split("x")) for g in sys.argv[1].split(",")]
cyclist, reps, out = [int(c) for c in sys.argv[2].split(",")], int(sys.argv[3]), sys.argv[4]
COSTMAX = float(os.environ.get("TN_COSTMAX", "2e13"))     # contract only below this FLOP count
CPUMAX = float(os.environ.get("TN_CPUMAX", "2e10"))       # NumPy baseline only below this
MEMLIM = os.environ.get("TN_MEMLIMIT", "8GiB")

s2 = 1 / np.sqrt(2)
SQX = np.array([[1, -1j], [-1j, 1]]) * s2
SQY = np.array([[1, -1], [1, 1]]) * s2
SQW = np.array([[1, -np.sqrt(1j)], [np.sqrt(-1j), 1]]) * s2
CZ = np.diag([1, 1, 1, -1]).astype(np.complex128)


def grid_circuit(R, C, cycles, seed=3):
    """Sycamore-like: per cycle a random sqrt(X|Y|W) on every qubit (never the same
    one twice in a row), then CZ on one of four edge patterns; final 1-qubit layer."""
    rng = np.random.default_rng(seed)
    q = lambda r, c: r * C + c
    pats = []
    for kind, par in (("h", 0), ("v", 0), ("h", 1), ("v", 1)):
        e = []
        for r in range(R):
            for c in range(C):
                if kind == "h" and c % 2 == par and c + 1 < C: e.append((q(r, c), q(r, c + 1)))
                if kind == "v" and r % 2 == par and r + 1 < R: e.append((q(r, c), q(r + 1, c)))
        pats.append(e)
    last = [-1] * (R * C)
    gates = []
    def layer1():
        for i in range(R * C):
            k = rng.choice([j for j in range(3) if j != last[i]]); last[i] = k
            gates.append(("u", i, (SQX, SQY, SQW)[k]))
    for cyc in range(cycles):
        layer1()
        for a, b in pats[cyc % 4]:
            gates.append(("cz", a, b))
    layer1()
    return gates


def network_args(n, gates, bits, dtype):  # [tn-build]
    """Interleaved operands for cuTensorNet: |0> vectors, gate tensors U[out,in] and
    CZ[a_out,b_out,a_in,b_in], projections on <bits| -> a scalar."""
    args, cur, nxt = [], list(range(n)), n
    e0 = np.array([1, 0], dtype)
    for i in range(n):
        args += [e0, [cur[i]]]
    for g in gates:
        if g[0] == "u":
            args += [g[2].astype(dtype), [nxt, cur[g[1]]]]; cur[g[1]] = nxt; nxt += 1
        else:
            a, b = g[1], g[2]
            args += [CZ.reshape(2, 2, 2, 2).astype(dtype), [nxt, nxt + 1, cur[a], cur[b]]]
            cur[a], cur[b] = nxt, nxt + 1; nxt += 2
    for i in range(n):
        v = np.zeros(2, dtype); v[bits[i]] = 1
        args += [v, [cur[i]]]
    args.append([])          # output modes: none (a scalar)
    return args  # [/tn-build]


def cpu_contract(args, path):
    """Pairwise contraction on the CPU along cuTensorNet's path (opt_einsum format:
    remove the pair, append the result); every mode joins exactly two tensors."""
    ops = [(np.asarray(args[i]), list(args[i + 1])) for i in range(0, len(args) - 1, 2)]
    for i, j in path:
        (a, ma), (b, mb) = ops[i], ops[j]
        for k in sorted((i, j), reverse=True):
            ops.pop(k)
        shared = [m for m in ma if m in mb]
        c = np.tensordot(a, b, axes=([ma.index(m) for m in shared], [mb.index(m) for m in shared]))
        ops.append((c, [m for m in ma if m not in shared] + [m for m in mb if m not in shared]))
    return complex(ops[0][0])


res = {"cycles": cyclist, "runs": []}
for cycles, (R, C) in [(c, g) for c in cyclist for g in grids]:
    n = R * C
    gates = gate_list = grid_circuit(R, C, cycles)
    rng = np.random.default_rng(n)
    bits = [0] * n if n <= 0 else list(rng.integers(0, 2, n))
    dtype = np.complex64
    args = network_args(n, gates, bits, dtype)
    gargs = [cp.asarray(a) if isinstance(a, np.ndarray) else a for a in args]
    rec = dict(grid=f"{R}x{C}", n=n, cycles=cycles, ntensors=(len(args) - 1) // 2,
               state_vector_GiB=8 * 2 ** n / 2 ** 30)
    # [tn-run]
    net = Network(*gargs, options=NetworkOptions(memory_limit=MEMLIM))
    t0 = time.perf_counter()
    path, info = net.contract_path(optimize={"samples": 16, "threads": 8})
    rec["t_path"] = time.perf_counter() - t0
    rec.update(opt_cost=float(info.opt_cost), largest_intermediate=float(info.largest_intermediate),
               num_slices=int(info.num_slices))
    print(json.dumps(rec), flush=True)
    if info.opt_cost < COSTMAX:
        times = []
        for r in range(reps + 1):
            t0 = time.perf_counter()
            amp = complex(net.contract())          # returns a 0-d CuPy array
            dt = time.perf_counter() - t0
            if r: times.append(dt)
        rec.update(amp_tn=[amp.real, amp.imag], t_contract=min(times),
                   t_contract_med=float(np.median(times)),
                   flops_per_s=float(info.opt_cost) / min(times))
    # [/tn-run]
    net.free()
    # state-vector check
    if 8 * 2 ** n * 2 < mem_available_bytes() - 6 * 2 ** 30:
        s = CuSV(n, np.complex64)
        cp.cuda.Device().synchronize(); t0 = time.perf_counter()
        s.run(gates); cp.cuda.Device().synchronize()
        rec["t_sv"] = time.perf_counter() - t0
        idx = sum(int(b) << i for i, b in enumerate(bits))
        a = complex(s.sv[idx]); rec["amp_sv"] = [a.real, a.imag]
        if "amp_tn" in rec:
            rec["rel_err_vs_sv"] = abs(complex(*rec["amp_tn"]) - a) / abs(a)
        s.close(); del s; cp.get_default_memory_pool().free_all_blocks()
    # NumPy tensordot on the CPU with the same path
    if info.opt_cost < CPUMAX and info.num_slices == 1:
        t0 = time.perf_counter()
        a = cpu_contract(args, path)
        rec["t_cpu"] = time.perf_counter() - t0
        rec["amp_cpu"] = [a.real, a.imag]
    res["runs"].append(rec); print(json.dumps(rec), flush=True)
    dump(out, res)
dump(out, res)
