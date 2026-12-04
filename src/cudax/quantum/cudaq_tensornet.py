# cudaq_tensornet.py: the same wide brickwork circuit as tn_chain_expect.py (seed 11)
# through the CUDA-Q targets tensornet, tensornet-mps and nvidia (state vector).
#   python cudaq_tensornet.py tensornet,tensornet-mps,nvidia 20,24,28,32,64,128 DEPTH REPS out.json
import sys, os, time, json, warnings
warnings.filterwarnings("ignore")
import numpy as np
import cudaq
from cudaq import spin
sys.path.insert(0, os.path.dirname(__file__))
from qcommon import random_layers, mem_available_bytes, dump

targets = sys.argv[1].split(",")
nlist = [int(x) for x in sys.argv[2].split(",")]
depth, reps, out = int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
TMAX = float(os.environ.get("CQ_TMAX", "60"))


def build(n, depth):
    kernel, th = cudaq.make_kernel(list)
    q = kernel.qalloc(n)
    k = 0
    for l in range(depth):
        for i in range(n):
            kernel.ry(th[k], q[i]); kernel.rz(th[k + 1], q[i]); k += 2
        for i in range(l % 2, n - 1, 2):
            kernel.cx(q[i], q[i + 1])
    return kernel


res = {"depth": depth, "runs": []}
dead = set()
for n in nlist:
    angles = [float(a) for a in random_layers(n, depth, seed=11)[0]]
    kernel = build(n, depth)
    ops = {"z0": spin.z(0), "mz": sum(spin.z(i) for i in range(n)) / n}
    for t in targets:
        if t in dead or (t == "nvidia" and 8 * 2 ** n * 1.5 > mem_available_bytes() - 6 * 2 ** 30):
            continue
        cudaq.set_target(t)
        rec = dict(n=n, target=t, depth=depth)
        for name, H in ops.items():
            ts = []
            for r in range(reps + 1):
                t0 = time.perf_counter()
                v = cudaq.observe(kernel, H, angles).expectation()
                dt = time.perf_counter() - t0
                if r: ts.append(dt)
                else: rec["first_" + name] = dt
                if dt > TMAX: break
            rec[name] = v; rec["t_" + name] = min(ts) if ts else dt
            if dt > TMAX: dead.add(t); break
        res["runs"].append(rec); print(json.dumps(rec), flush=True)
    dump(out, res)
dump(out, res)
