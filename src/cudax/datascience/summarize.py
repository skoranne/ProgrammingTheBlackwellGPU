# summarize.py <log dir>: print the tables used in the data-science section from the R-lines of the logs.
import glob, json, os, sys
from collections import defaultdict

d = sys.argv[1] if len(sys.argv) > 1 else "logs"
recs = []
for f in sorted(glob.glob(os.path.join(d, "*.log"))):
    for line in open(f):
        if line.startswith("R {"):
            r = json.loads(line[2:]); r["_file"] = os.path.basename(f); recs.append(r)

print("== probes (GPU state at start of each run)")
for r in recs:
    if r["kind"] == "probe":
        print(f"  {r['_file']:22s} tiny {r['tiny_us_med']:8.1f} us  bw {r['bw_gbs_med']:6.1f} GB/s  load {r['loadavg']}")

print("== dataframe ops: min seconds (median)")
df = defaultdict(dict)
for r in recs:
    if r["kind"] == "op":
        df[(r["rows"], r["op"])][r["lib"]] = (r["min"], r["median"], r["check"])
    if r["kind"] == "make":
        df[(r["rows"], "make")][r["lib"]] = (r["seconds"], r["seconds"], None)
for (rows, op), v in sorted(df.items()):
    p = v.get("pandas", (None,))[0]
    line = f"  {rows:>9d} {op:8s}"
    for lib in ["pandas", "cudf", "pandas+cudf.pandas"]:
        if lib in v:
            mn, md, ck = v[lib]
            sp = f" x{p / mn:6.1f}" if p and lib != "pandas" else ""
            line += f" | {lib[:12]:12s} {mn:9.4f} ({md:9.4f}){sp} chk={ck}"
    print(line)

print("== ML: min seconds (median) check")
for r in recs:
    if r["kind"] == "ml":
        print(f"  {r['task']:7s} {r['lib']:18s} {r['size']:>8d} {r['min']:9.4f} ({r['median']:9.4f}) chk={r['check']}")

print("== graph")
for r in recs:
    if r["kind"] == "graph":
        print(f"  scale {r['scale']} n={r['n']} m={r['m_undirected']} gen={r['gen_s']:.3f} build={r['build_s']:.3f}")
    if r["kind"] == "nxbuild":
        print(f"  scale {r['scale']} networkx build {r['seconds']:.2f} s")
    if r["kind"] == "algo1":
        print(f"  scale {r['scale']} {r['algo']} {r['lib']} {r['seconds']:.4f}")
for r in recs:
    if r["kind"] == "algo":
        teps = r["m"] / r["min"]
        print(f"  {r['algo']:8s} {r['lib']:11s} s{r['scale']} m={r['m']:>9d} {r['min']:9.4f} ({r['median']:9.4f}) "
              f"{teps / 1e6:9.1f} Medges/s chk={r['check']}")

print("== vector search")
for r in recs:
    if r["kind"] == "build":
        print(f"  build  {r['_file']:14s} {r['lib']:20s} {r['min']:9.3f} ({r['median']:9.3f}) n={r['n']}")
    if r["kind"] == "search":
        print(f"  search {r['_file']:14s} {r['lib']:20s} {str(r['param']):6s} recall {r['recall']:.4f} "
              f"QPS {r['qps']:12.0f} t={r['min']:.4f} ({r['median']:.4f})")
    if r["kind"] == "latency":
        print(f"  latency {r['lib']} {r['param']} min {r['us_min']:.0f} us med {r['us_med']:.0f} us")

print("== RMM")
for r in recs:
    if r["kind"] in ("rmm", "skip", "fail"):
        print("  " + json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items() if k != "_file"}))
print("== I/O")
for r in recs:
    if r["kind"] in ("gds", "parquet_file"):
        print("  " + json.dumps({k: v for k, v in r.items() if k != "_file"}))
    if r["kind"] == "io":
        print(f"  {r['op']:24s} {r['gbs_max']:7.2f} GB/s  min {r['min']:.3f} s med {r['median']:.3f} s")
    if r["kind"] == "parquet":
        print(f"  parquet {r['op']:12s} min {r['min']:.3f} s med {r['median']:.3f} s")
