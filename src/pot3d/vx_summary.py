#!/usr/bin/env python3
"""vx_summary.py LABEL CASE VXOUT [FORTRAN_RUN_DIR] -- summarise the stdout of a VCODE runtime running
pot3d.vc (the result tuple of pot3d.nesl:
  (ncg, epsn, Wr, Wt, Wp, W, err_vs_exact, solve_seconds, sum(x), hist)
printed one value per line) as one line in the format of the Fortran/Julia summaries, and, with a
Fortran run directory, compare energies and the residual history (every 10th iteration)."""
import re, sys

def parse_vx(path):
    vals = []
    for line in open(path, errors="replace"):
        m = re.search(r"\(([^()]*)\)\s*$", line)   # NESL's "Exiting.." may precede the first value
        if m:
            vals.append(m.group(1).split())
    if len(vals) < 10:
        raise SystemExit(f"{path}: expected 10 result values, got {len(vals)}")
    v = vals[-10:]
    f = lambda i: float(v[i][0])
    return dict(iters=int(v[0][0]), resid=f(1), Wr=f(2), Wt=f(3), Wp=f(4), W=f(5), err=f(6),
                solve=f(7), chk=f(8), hist=[float(x) for x in v[9]])

def parse_fortran(d):
    hist, en = {}, {}
    for line in open(f"{d}/pot3d.out"):
        m = re.match(r"\s*Iteration:\s+(\d+)\s+Residual:\s+(\S+)", line)
        if m:
            hist[int(m.group(1))] = float(m.group(2))
        m = re.match(r"(Energy in B[rtp]|Magnetic energy)\*?\*?2? = (\S+)", line)
        if m:
            en[m.group(1)] = float(m.group(2))
        m = re.match(r"\s*Number of iterations =\s+(\d+)", line)
        if m:
            en["iters"] = int(m.group(1))
    return hist, en

def main():
    label, case, out = sys.argv[1:4]
    r = parse_vx(out)
    stats = ""
    for line in open(out, errors="replace"):
        if line.startswith("{\"backend\""):
            stats = line.strip()
    print(f"nesl {label} {case} iters={r['iters']} resid={r['resid']:.15e} Wr={r['Wr']:.15e} "
          f"Wt={r['Wt']:.15e} Wp={r['Wp']:.15e} W={r['W']:.15e} solve_s={r['solve']:.4f} "
          f"per_iter_ms={1e3 * r['solve'] / max(r['iters'], 1):.4f} err_vs_exact={r['err']:.3e}")
    if stats:
        print(f"stats {label} {case} {stats}")
    if len(sys.argv) > 4:
        fh, fe = parse_fortran(sys.argv[4])
        # NESL history: iteration 0, then every 10th, then the final iteration (as Julia/Fortran)
        its = [0] + [10 * (i + 1) for i in range(len(r["hist"]) - 2)] + [r["iters"]]
        rel = [abs(e - fh[i]) / abs(fh[i]) for i, e in zip(its, r["hist"]) if i in fh]
        dW = abs(r["W"] - fe["Magnetic energy"]) / fe["Magnetic energy"]
        print(f"compare_fortran {label} {case} fortran_iters={fe.get('iters')} nesl_iters={r['iters']} "
              f"rel_dW={dW:.3e} history_points={len(rel)} max_rel_resid_hist={max(rel):.3e} "
              f"median_rel_resid_hist={sorted(rel)[len(rel) // 2]:.3e}")

main()
