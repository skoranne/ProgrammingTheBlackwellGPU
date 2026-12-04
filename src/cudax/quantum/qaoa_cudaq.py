# qaoa_cudaq.py: QAOA for MaxCut on random 3-regular graphs with CUDA-Q.
#   python qaoa_cudaq.py time  nvidia,qpp-cpu 12,16,20,24 P ROUNDS out.json
#       time of one cudaq.observe (energy at fixed angles) per target, interleaved
#   python qaoa_cudaq.py opt   nvidia 16,20 P ITERS out.json
#       full optimization (COBYLA), approximation ratio against brute-force MaxCut
import sys, os, time, json, warnings
warnings.filterwarnings("ignore")
import numpy as np, networkx as nx
import cudaq
from cudaq import spin
sys.path.insert(0, os.path.dirname(__file__))
from qcommon import dump

mode, targets = sys.argv[1], sys.argv[2].split(",")
nlist = [int(x) for x in sys.argv[3].split(",")]
p, k, out = int(sys.argv[4]), int(sys.argv[5]), sys.argv[6]


@cudaq.kernel  # [qaoa]
def qaoa(n: int, edges_a: list[int], edges_b: list[int], gamma: list[float], beta: list[float]):
    q = cudaq.qvector(n)
    h(q)
    for layer in range(len(gamma)):
        for e in range(len(edges_a)):          # exp(-i gamma Z_a Z_b)
            x.ctrl(q[edges_a[e]], q[edges_b[e]])
            rz(2.0 * gamma[layer], q[edges_b[e]])
            x.ctrl(q[edges_a[e]], q[edges_b[e]])
        for i in range(n):
            rx(2.0 * beta[layer], q[i])


def maxcut_hamiltonian(edges):
    H = 0
    for a, b in edges:          # cut(a,b) = (1 - Z_a Z_b)/2; we minimize -cut
        H += 0.5 * spin.z(a) * spin.z(b) - 0.5 * spin.i(a) * spin.i(b)
    return H  # [/qaoa]


def brute_force_maxcut(n, edges):
    x = np.arange(2 ** n, dtype=np.int64)
    cut = np.zeros(2 ** n, dtype=np.int32)
    for a, b in edges:
        cut += (((x >> a) ^ (x >> b)) & 1).astype(np.int32)
    return int(cut.max())


TMAX = float(os.environ.get("QA_TMAX", "60"))
dead = set()
res = {"mode": mode, "p": p, "runs": []}
for n in nlist:
    G = nx.random_regular_graph(3, n, seed=n)
    edges = sorted(G.edges())
    ea, eb = [a for a, b in edges], [b for a, b in edges]
    H = maxcut_hamiltonian(edges)
    rng = np.random.default_rng(1)
    if mode == "time":
        g0 = list(rng.uniform(0, 1, p)); b0 = list(rng.uniform(0, 1, p))
        times, first, vals = {t: [] for t in targets if t not in dead}, {}, {}
        for r in range(k + 1):
            for t in list(times):
                if t in dead: continue
                cudaq.set_target(t)
                t0 = time.perf_counter()
                e = cudaq.observe(qaoa, H, n, ea, eb, g0, b0).expectation()
                dt = time.perf_counter() - t0
                (times[t].append(dt) if r else first.__setitem__(t, dt)); vals[t] = e
                if dt > TMAX: dead.add(t)
        for t in times:
            if not times[t]: continue
            rec = dict(n=n, p=p, target=t, nedges=len(edges), first=first[t], tmin=min(times[t]),
                       tmed=float(np.median(times[t])), energy=vals[t])
            res["runs"].append(rec); print(json.dumps(rec), flush=True)
    else:
        cudaq.set_target(targets[0])
        best = brute_force_maxcut(n, edges)
        calls = [0]
        def cost(x):
            calls[0] += 1
            return cudaq.observe(qaoa, H, n, ea, eb, list(x[:p]), list(x[p:])).expectation()
        opt = cudaq.optimizers.COBYLA(); opt.max_iterations = k  # [opt]
        opt.initial_parameters = list(rng.uniform(0, 0.5, 2 * p))
        t0 = time.perf_counter()
        energy, params = opt.optimize(2 * p, lambda x: cost(np.array(x)))  # [/opt]
        topt = time.perf_counter() - t0
        # sample the optimized circuit: most frequent bitstring and its cut
        t0 = time.perf_counter()
        counts = cudaq.sample(qaoa, n, ea, eb, list(params[:p]), list(params[p:]), shots_count=10000)
        tsamp = time.perf_counter() - t0
        def cut_of(bs):
            return sum(1 for a, b in edges if bs[a] != bs[b])
        sampled = {bs: c for bs, c in counts.items()}
        best_sampled = max(cut_of(bs) for bs in sampled)
        mean_cut = sum(cut_of(bs) * c for bs, c in sampled.items()) / sum(sampled.values())
        p_opt = sum(c for bs, c in sampled.items() if cut_of(bs) == best) / sum(sampled.values())
        rec = dict(n=n, p=p, target=targets[0], nedges=len(edges), maxcut=best, energy=energy,
                   ratio=-energy / best, calls=calls[0], t_opt=topt, t_per_call=topt / calls[0],
                   t_sample=tsamp, best_sampled_cut=best_sampled, mean_sampled_cut=mean_cut,
                   p_optimal=p_opt, params=list(params))
        res["runs"].append(rec); print(json.dumps(rec), flush=True)
    dump(out, res)
dump(out, res)
