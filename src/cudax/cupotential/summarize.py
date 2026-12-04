"""summarize.py artifacts_dir: derived numbers for the cuPotential section
(pair rates, speedups) from ewald_water10k.log and ewald_scale.log."""
import sys, os
d = sys.argv[1]
rows = {}
for line in open(os.path.join(d, "ewald_water10k.log")):
    if line.startswith("CSV,") and not line.startswith("CSV,variant"):
        f = line.strip().split(",")
        rows[f[1]] = dict(sr=float(f[12]), sf=float(f[14]), rf=float(f[15]), tot=float(f[17]))  # minima
npairs = None
for line in open(os.path.join(d, "ewald_water10k.log")):
    if line.startswith("ordered pairs"):
        npairs = int(line.split(":")[1])
out = [f"ordered pairs in rc (water_10k): {npairs}; all times are minima over the rounds"]
cpu = rows["cpu_gauss1_f64"]
for k, r in rows.items():
    rate = f"{npairs / r['sr'] / 1e6:8.3f} Gpairs/s" if not k.startswith("cupo6") else "  (P6: only O-O pairs, rate n/a)"
    out.append(f"{k:16s} short-range {rate}  "
               f"total {r['tot']:9.3f} ms  speedup vs CPU total {cpu['tot'] / r['tot']:7.1f}x  "
               f"short-range vs CPU {cpu['sr'] / r['sr']:6.1f}x")
out.append("scaling (short-range only):")
sc = {}
for line in open(os.path.join(d, "ewald_scale.log")):
    if line.startswith("SCALE,") and not line.startswith("SCALE,variant"):
        f = line.strip().split(",")
        sc[(f[1], int(f[2]))] = (int(f[3]), float(f[7]), int(f[10]))
for rep in (1, 2, 3):
    np_ = sc[("cpu_gauss1_f64", rep)][2]
    for v in ("cupo1_f32_std", "cupo1_f64_std", "gauss1_f32_std", "gauss1_f64_std", "cpu_gauss1_f64"):
        n, t, _ = sc[(v, rep)]
        out.append(f"  rep {rep} N={n:6d} {v:16s} {t:9.4f} ms  {np_ / t / 1e6:8.3f} Gpairs/s")
open(os.path.join(d, "summary.txt"), "w").write("\n".join(out) + "\n")
print("\n".join(out))
