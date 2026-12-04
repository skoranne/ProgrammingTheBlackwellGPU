# sv_cudaq_scaling.py: qubit scaling of a state-vector circuit with CUDA-Q.
# One process, targets interleaved round by round:
#   python sv_cudaq_scaling.py nvidia,nvidia-fp64,qpp-cpu 10,12,...,30 DEPTH ROUNDS out.json
# Circuit: DEPTH brickwork layers of Ry Rz on every qubit + CX (qcommon.random_layers);
# timed operation: cudaq.observe(kernel, Z0, angles) (simulate + expectation value).
import sys, time, json, warnings
warnings.filterwarnings("ignore")
import numpy as np
import cudaq
from cudaq import spin
sys.path.insert(0, __import__("os").path.dirname(__file__))
from qcommon import random_layers, mem_available_bytes, dump

targets = sys.argv[1].split(",")
nlist = [int(x) for x in sys.argv[2].split(",")]
depth, rounds, out = int(sys.argv[3]), int(sys.argv[4]), sys.argv[5]
TMAX = float(__import__("os").environ.get("SV_TMAX", "40"))   # drop a target beyond this time per run


def build(n, depth):  # [build]
    kernel, th = cudaq.make_kernel(list)
    q = kernel.qalloc(n)
    k = 0
    for l in range(depth):
        for i in range(n):
            kernel.ry(th[k], q[i]); kernel.rz(th[k + 1], q[i]); k += 2
        for i in range(l % 2, n - 1, 2):
            kernel.cx(q[i], q[i + 1])
    return kernel  # [/build]


def set_target(t):
    if t == "nvidia-fp64":      # the separate target name is deprecated in 0.17
        cudaq.set_target("nvidia", option="fp64")
    else:
        cudaq.set_target(t)


bytes_per_amp = {"nvidia": 8, "nvidia-fp64": 16, "qpp-cpu": 16}
res = {"depth": depth, "rounds": rounds, "runs": [], "agree": []}
dropped = set()
for n in nlist:
    angles, _ = random_layers(n, depth)
    angles = [float(a) for a in angles]
    kernel = build(n, depth)
    H = spin.z(0)
    active = []
    for t in targets:
        need = bytes_per_amp[t] * 2 ** n
        if t in dropped:
            continue
        if need * 1.3 > mem_available_bytes() - 6 * 2 ** 30:
            print(f"skip {t} n={n}: state {need/2**30:.1f} GiB, available {mem_available_bytes()/2**30:.1f} GiB", flush=True)
            continue
        active.append(t)
    times = {t: [] for t in active}
    vals = {}
    first = {}
    for r in range(rounds + 1):   # round 0 = warm-up (JIT of the kernel for this target)
        for t in list(active):
            set_target(t)
            t0 = time.perf_counter()
            e = cudaq.observe(kernel, H, angles).expectation()
            dt = time.perf_counter() - t0
            if r == 0:
                first[t] = dt
            else:
                times[t].append(dt)
            vals[t] = e
            if dt > TMAX:
                active.remove(t); dropped.add(t)
    for t in times:
        if times[t]:
            rec = dict(n=n, target=t, first=first[t], times=times[t], tmin=min(times[t]),
                       tmed=float(np.median(times[t])), z0=vals[t], state_bytes=bytes_per_amp[t] * 2 ** n)
            res["runs"].append(rec)
            print(json.dumps({k: rec[k] for k in ("n", "target", "first", "tmin", "tmed", "z0")}), flush=True)
    # state agreement between the targets for small n
    if n <= 20:
        st = {}
        for t in targets:
            if t in dropped:
                continue
            set_target(t)
            st[t] = np.array(cudaq.get_state(kernel, angles), dtype=np.complex128)
        ref = st.get("nvidia-fp64")
        if ref is not None:
            for t, v in st.items():
                fid = abs(np.vdot(ref, v)) ** 2
                rec = dict(n=n, target=t, fidelity_vs_fp64=fid, one_minus_fid=1 - fid,
                           max_abs_diff=float(np.max(np.abs(ref - v))))
                res["agree"].append(rec); print(json.dumps(rec), flush=True)
    dump(out, res)
dump(out, res)
