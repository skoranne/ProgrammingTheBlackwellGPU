# summarize.py: reduce the JSON-line logs of the optimization experiments to the numbers quoted in
# the book (minimum and median over rounds). usage: python3 summarize.py LOGDIR > summary.txt
import sys, json, glob, os, statistics as st
from collections import defaultdict

d = sys.argv[1]


def rows(pat):
    out = []
    for f in sorted(glob.glob(os.path.join(d, pat))):
        for l in open(f):
            l = l.strip()
            if l.startswith("{"):
                try: r = json.loads(l)
                except json.JSONDecodeError: continue
                r["lib"] = "cudss07" if "cudss07" in f else ""
                out.append(r)
    return out


def mm(v): return (min(v), st.median(v)) if v else (float("nan"), float("nan"))


print("# LP (min / median wall s over rounds; objective; max violation; iterations)")
g = defaultdict(list)
for r in rows("lp_*.log") + rows("tol_*.log") + rows("lp_ref.log"):
    if r.get("round", 0) < 0: continue
    k = (r["problem"], r["solver"] + r["lib"], r["method"], r.get("tol"), r.get("prec", -1))
    g[k].append(r)
for k in sorted(g, key=lambda k: (k[0], k[1], k[2], str(k[3]), k[4])):
    v = g[k]; w = mm([x["wall_s"] for x in v]); s = mm([x["solver_s"] for x in v])
    x = v[0]
    print(f"{k[0]:18s} {k[1]:13s} {k[2]:11s} tol={k[3]} prec={k[4]} n={len(v)} wall={w[0]:.4f}/{w[1]:.4f} "
          f"solver={s[0]:.4f}/{s[1]:.4f} obj={x['obj']:.10g} viol={x['viol']:.3g} it={x.get('iters')} "
          f"by={x.get('solved_by')} st={x['status']} load={min(y.get('load', 0) for y in v):.1f}-{max(y.get('load', 0) for y in v):.1f}")

print("\n# MILP")
g = defaultdict(list)
for r in rows("milp_*.log"):
    if r.get("round", 0) < 0: continue
    g[(r["problem"], r["solver"])].append(r)
for k in sorted(g):
    v = g[k]
    for x in v:
        print(f"{k[0]:12s} {k[1]:6s} r={x['round']} wall={x['wall_s']:.2f} obj={x['obj']:.6f} gap={x['mip_gap']:.3g} "
              f"bound={x['bound']:.6f} nodes={x['nodes']} viol={x['viol']:.2g} st={x['status']} load={x.get('load', 0):.1f}")

print("\n# VRP")
g = defaultdict(list)
for r in rows("vrp_*.log"): g[(r["n"], r["tl"], r["solver"])].append(r)
for k in sorted(g):
    v = g[k]
    vs = [x["vehicles"] for x in v]; ds = [x["distance"] for x in v]
    best = min(v, key=lambda x: (x["vehicles"], x["distance"]))
    print(f"n={k[0]} tl={k[1]} {k[2]:7s} runs={len(v)} vehicles={vs} dist min/med={min(ds):.2f}/{st.median(ds):.2f} "
          f"best=({best['vehicles']},{best['distance']:.2f}) wall med={st.median([x['wall_s'] for x in v]):.2f} "
          f"late={max(x['max_late'] for x in v):.3g} over={max(x['overload'] for x in v)} miss={max(x['missing'] for x in v)}")

print("\n# API")
for r in rows("api*.log"): print(r)

print("\n# cuBQL / kd-tree")
g = defaultdict(list)
for r in rows("cubql.log") + rows("kdtree_cpu.log"):
    if r.get("check"): print("check", r); continue
    k = (r["bench"], r["dev"], r.get("N", r.get("n")), r.get("K", r.get("obs")))
    g[k].append(r)
for k in sorted(g, key=str):
    v = g[k]; b = mm([x["build_s"] for x in v]); q = mm([x["query_s"] for x in v])
    print(f"{k} n={len(v)} build={b[0]:.4f}/{b[1]:.4f} query={q[0]:.4f}/{q[1]:.4f} vis={v[0].get('visible')} "
          f"dist={v[0].get('mean_dist')}")
