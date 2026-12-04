#!/usr/bin/env python3
"""summarize.py results/bench_*.txt -- markdown tables (best of all rounds) from bench_all.sh logs.
For every host file: one row per (implementation, case) with the fastest solve time, the time per
PCG iteration, iterations, relative difference of the magnetic energy W from the host's Fortran
reference (gfortran 1 rank, else nvfortran CPU 1 rank), the max relative difference of the residual
history (every 10th iteration) from that reference, and the GPU utilisation recorded with the
fastest run (other users' load on a shared GPU)."""
import collections, re, sys

def kv(s):
    return dict(re.findall(r"(\w+)=(\S+)", s))

def load(path):
    runs = collections.OrderedDict()   # (impl, case, round) -> dict
    for line in open(path, errors="replace"):
        m = re.match(r"(\S+) round=(\d+) impl=(\S+) \| (.*)", line.rstrip("\n"))
        if not m:
            continue
        rnd, impl, payload = int(m.group(2)), m.group(3), m.group(4)
        w = payload.split()
        if w[0] in ("fortran", "julia", "nesl", "nesljl"):
            case = w[2] if w[0] != "nesljl" else w[2]
            d = runs.setdefault((impl, case, rnd), {"impl": impl, "case": case})
            d.update(kv(payload)); d["kind"] = w[0]
            if w[0] == "fortran":
                d["solve_s"] = d.get("potfld_s"); d["variant"] = w[1]
            if w[0] == "julia" and "compare_fortran" in payload:
                d["max_rel_resid_hist"] = kv(payload.split("compare_fortran")[1]).get("max_rel_resid_hist")
                d["max_rel_phi"] = kv(payload.split("compare_fortran")[1]).get("max_rel_phi")
        elif w[0] in ("stats", "compare_fortran", "wall"):
            case = w[2]
            d = runs.setdefault((impl, case, rnd), {"impl": impl, "case": case})
            if w[0] == "stats":
                d["stats"] = " ".join(w[3:])
            else:
                d.update({("cf_" + k if w[0] == "compare_fortran" else k): v for k, v in kv(payload).items()})
    return list(runs.values())

def refs(runs):
    ref = {}
    for r in runs:
        if r["kind"] == "fortran" and r.get("np") == "1" and r["variant"] in ("gnu", "nv-cpu"):
            ref.setdefault(r["case"], float(r["W"]))
    return ref

def main():
    allruns = {p: [r for r in load(p) if r.get("solve_s") and r.get("iters")] for p in sys.argv[1:]}
    gref = {}
    for runs in allruns.values():        # hosts without a Fortran build use another host's W
        for k, v in refs(runs).items():
            gref.setdefault(k, v)
    for path in sys.argv[1:]:
        host = re.search(r"bench_(.*)\.txt", path).group(1)
        runs = allruns[path]
        ref = dict(gref); ref.update(refs(runs))
        best = {}
        count = collections.Counter()
        for r in runs:
            k = (r["impl"], r["case"]); count[k] += 1
            if k not in best or float(r["solve_s"]) < float(best[k]["solve_s"]):
                best[k] = r
        print(f"\n#### {host}\n")
        print("| impl | case | iters | best solve [s] | ms / iter | rounds | rel. dW vs Fortran | max rel. resid-history diff | GPU util % (others) |")
        print("|---|---|---:|---:|---:|---:|---:|---:|---|")
        for (impl, case), r in sorted(best.items(), key=lambda x: (x[0][1], x[0][0])):
            it = int(r["iters"]); t = float(r["solve_s"])
            dW = abs(float(r["W"]) - ref[case]) / ref[case] if case in ref else float("nan")
            hist = r.get("max_rel_resid_hist") or r.get("cf_max_rel_resid_hist") or "-"
            util = r.get("gpu_util") or r.get("pre_util") or "-"
            name = impl + (f" (np={r['np']})" if r["kind"] == "fortran" else "")
            print(f"| {name} | {case} | {it} | {t:.3f} | {1e3 * t / it:.3f} | {count[(impl, case)]} | {dW:.1e} | {hist} | {util} |")

main()
