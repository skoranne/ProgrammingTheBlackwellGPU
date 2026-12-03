#!/usr/bin/env python3
"""Turn the RESULT lines in raw/ into results.csv, summary.txt and the
pgfplots / tabular fragments that the chapters \\input.  No number in the
book is typed by hand: rerun this after rerunning the benchmarks."""
import collections
import csv
import os
import re

HERE = os.path.dirname(os.path.abspath(__file__))
RAW = os.path.join(HERE, "raw")

# device key -> (raw file, label, kind, "all threads" count)
CPUS = [
    ("mac", "mac_cpu_run1.txt", "Core i9-9880H", 8),
    ("xeon", "xeon_cpu.txt", "2$\\times$Xeon E5-2680 v3", 24),
    ("tx2", "tx2_cpu.txt", "Cortex-A57 (TX2)", 4),
    ("gb10", "spark_cpu.txt", "X925+A725 (GB10)", 20),
]
GPUS = [
    ("k600", "xeon_gpu.txt", "Quadro K600"),
    ("tx2", "tx2_gpu.txt", "Tegra X2 GPU"),
    ("gb10", "spark_gpu.txt", "GB10 GPU"),
]
# kernel -> (title, divisor, unit of the rate, chapter)
KERNELS = collections.OrderedDict([
    ("triad", ("STREAM triad", 1e9, "GB/s", 4)),
    ("lower", ("Lower-case conversion", 1e9, "GB/s", 8)),
    ("collatz", ("Collatz sequence lengths", 1e9, "$10^9$ steps/s", 10)),
    ("merit", ("Merit-factor search", 1e9, "$10^9$ lags/s", 10)),
    ("sort", ("Sorting $2^{22}$ keys", 1e6, "$10^6$ keys/s", 10)),
    ("apsp", ("Floyd--Warshall APSP", 1e9, "$10^9$ updates/s", 11)),
    ("pi", ("Midpoint rule for $\\pi$", 1e9, "$10^9$ points/s", 13)),
    ("matmul", ("Matrix multiply", 1e9, "GFLOP/s", 13)),
    ("los", ("Line of sight", 1e9, "$10^9$ steps/s", 16)),
    ("pdf", ("Pair distribution function", 1e9, "$10^9$ pairs/s", 17)),
    ("sar", ("SAR range compression", 1e9, "$10^9$ CMAC/s", 19)),
    ("fplan", ("Floorplan annealing", 1e6, "$10^6$ moves/s", 21)),
    ("power", ("Power estimation", 1e9, "$10^9$ gate-patterns/s", 23)),
])


def parse(path):
    rows = []
    if not os.path.exists(path):
        return rows
    for line in open(path):
        if not line.startswith("RESULT"):
            continue
        d = dict(kv.split("=", 1) for kv in line.split()[1:])
        rows.append(dict(kernel=d["kernel"], variant=d["variant"],
                         threads=int(d["threads"]), n=float(d["n"]),
                         seconds=float(d["seconds"]), work=float(d["work"]),
                         unit=d["unit"], check=float(d["check"])))
    return rows


def fmt(x, sig=3):
    """number with `sig` significant digits, no exponent"""
    if x == 0:
        return "0"
    import math
    d = sig - 1 - int(math.floor(math.log10(abs(x))))
    d = max(d, 0)
    s = f"{x:.{d}f}"
    return s


def fmt_time(s):
    if s >= 1:
        return f"{fmt(s)}\\,s"
    if s >= 1e-3:
        return f"{fmt(s * 1e3)}\\,ms"
    return f"{fmt(s * 1e6)}\\,$\\mu$s"


def main():
    allrows = []
    data = {}  # (device, kind, kernel, variant, threads) -> row (best time)
    for key, f, label, allt in CPUS:
        for r in parse(os.path.join(RAW, f)):
            r.update(device=key, kind="cpu")
            k = (key, "cpu", r["kernel"], r["variant"], r["threads"])
            if k not in data or r["seconds"] < data[k]["seconds"]:
                data[k] = r
    for key, f, label in GPUS:
        for r in parse(os.path.join(RAW, f)):
            r.update(device=key, kind="gpu")
            data[(key, "gpu", r["kernel"], r["variant"], 0)] = r
    scale = {}
    for kind, f in (("gpu", "spark_scale_gpu.txt"), ("cpu", "spark_scale_cpu.txt")):
        for r in parse(os.path.join(RAW, f)):
            scale[(kind, r["kernel"], r["variant"])] = r
    big10 = parse(os.path.join(RAW, "spark_big10.txt"))

    with open(os.path.join(HERE, "results.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["device", "kind", "kernel", "variant", "threads", "n",
                    "seconds", "work", "unit", "rate", "check"])
        for k in sorted(data):
            r = data[k]
            w.writerow([r["device"], r["kind"], r["kernel"], r["variant"],
                        r["threads"], f"{r['n']:.0f}", r["seconds"], r["work"],
                        r["unit"], r["work"] / r["seconds"], repr(r["check"])])

    def get(dev, kind, kern, variant, th):
        return data.get((dev, kind, kern, variant, th))

    cpu_label = {k: l for k, _, l, _ in CPUS}
    cpu_all = {k: a for k, _, _, a in CPUS}
    gpu_label = {k: l for k, _, l in GPUS}

    # ------------------------------------------------------------ checks
    lines = []
    bad = 0
    for kern in KERNELS:
        vals = [(k, r["check"]) for k, r in data.items()
                if k[2] == kern and r["n"] == max(
                    x["n"] for kk, x in data.items() if kk[2] == kern)]
        ref = vals[0][1]
        worst = max(abs(v - ref) / max(abs(ref), 1e-300) for _, v in vals)
        ok = worst < 2e-5
        bad += not ok
        lines.append((kern, len(vals), worst, ok))

    # ----------------------------------------------------------- summary
    S = []
    S.append("MEASURED RESULTS (best wall time; rate = work/time)\n")
    for kern, (title, div, unit, ch) in KERNELS.items():
        S.append(f"== {kern}: {title} [{unit.replace('$', '')}] (chapter {ch})")
        for key, _, label, allt in CPUS:
            for th in (1, allt):
                r = get(key, "cpu", kern, "cpu", th)
                if r:
                    S.append(f"  {key:5s} CPU {th:2d} thr  n={r['n']:.0f} "
                             f"{r['seconds']:.6f} s  rate {r['work'] / r['seconds'] / div:.4g}")
        for key, _, label in GPUS:
            for (d, kd, kn, v, th), r in sorted(data.items()):
                if d == key and kd == "gpu" and kn == kern:
                    S.append(f"  {key:5s} GPU {v:10s} n={r['n']:.0f} "
                             f"{r['seconds']:.6f} s  rate {r['work'] / r['seconds'] / div:.4g}")
        for kind in ("cpu", "gpu"):
            for (kd, kn, v), r in sorted(scale.items()):
                if kd == kind and kn == kern:
                    S.append(f"  gb10 SCALE {kind} {v:10s} n={r['n']:.0f} "
                             f"{r['seconds']:.6f} s  rate {r['work'] / r['seconds'] / div:.4g}")
    S.append("\n== other GPU measurements")
    for key, _, label in GPUS:
        for kn in ("h2d", "d2h", "launch_sync", "launch_queue"):
            r = get(key, "gpu", kn, "gpu", 0)
            if r:
                S.append(f"  {key:5s} {kn:12s} {r['seconds']:.6f} s for work {r['work']:.4g} {r['unit']}"
                         f" -> {r['work'] / r['seconds']:.4g} per s")
    for key, _, label, allt in CPUS:
        for th in (1, allt):
            r = get(key, "cpu", "memcpy", "cpu", th)
            if r:
                S.append(f"  {key:5s} memcpy {th} thr {r['work'] / r['seconds'] / 1e9:.4g} GB/s")
    S.append("\n== thread scaling (seconds)")
    for kern in ("triad", "matmul", "fplan", "merit"):
        for key, _, label, allt in CPUS:
            ths = sorted(th for (d, kd, kn, v, th) in data
                         if d == key and kd == "cpu" and kn == kern)
            S.append(f"  {kern:7s} {key:5s} " + "  ".join(
                f"{th}:{get(key, 'cpu', kern, 'cpu', th)['seconds']:.4f}" for th in ths))
    for r in big10:
        S.append(f"  gb10 apsp n={r['n']:.0f} 10 threads bound to the X925 cores: {r['seconds']:.6f} s")
    S.append("\n== result checks (relative spread of the check value over all devices)")
    for kern, cnt, worst, ok in lines:
        S.append(f"  {kern:8s} {cnt:2d} runs  spread {worst:.2e}  {'OK' if ok else 'MISMATCH'}")
    open(os.path.join(HERE, "summary.txt"), "w").write("\n".join(S) + "\n")

    # ------------------------------------------------------ per-kernel figs
    def bars(kern):
        title, div, unit, ch = KERNELS[kern]
        out = []  # (label, rate, style)
        for key, _, label, allt in CPUS:
            r1 = get(key, "cpu", kern, "cpu", 1)
            ra = get(key, "cpu", kern, "cpu", allt)
            if r1:
                one = "A725 core (GB10)" if key == "gb10" else label
                out.append((f"{one}, 1 thread", r1["work"] / r1["seconds"] / div, "cpuone"))
            if ra:
                out.append((f"{label}, {allt} threads", ra["work"] / ra["seconds"] / div, "cpuall"))
        for key, _, label in GPUS:
            for v, suffix in (("gpu", ""), ("gpu_tiled", " (tiled)"), ("gpu_cublas", " (cuBLAS)")):
                r = get(key, "gpu", kern, v, 0)
                if r:
                    out.append((label + suffix, r["work"] / r["seconds"] / div, "gpu"))
        return out

    for kern, (title, div, unit, ch) in KERNELS.items():
        b = bars(kern)
        if not b:
            continue
        b = b[::-1]  # first entry at the top
        lo = min(x[1] for x in b)
        hi = max(x[1] for x in b)
        import math
        xmin = 10 ** math.floor(math.log10(lo * 0.9))
        xmax = 10 ** math.ceil(math.log10(hi * 4))
        T = []
        T.append("% generated by data/aggregate.py -- do not edit")
        T.append("\\begin{tikzpicture}")
        T.append("\\begin{axis}[xbar, xmode=log, log origin=infty, width=0.70\\textwidth,"
                 f" height={0.47 * len(b) + 1.8:.1f}cm, bar width=6pt, ymin=-0.6, ymax={len(b) - 0.4},"
                 f" xmin={xmin:g}, xmax={xmax:g},"
                 " ytick={0,...," + str(len(b) - 1) + "}, yticklabels={" + ",".join("{" + x[0] + "}" for x in b) + "},"
                 " yticklabel style={font=\\footnotesize}, xticklabel style={font=\\footnotesize},"
                 f" xlabel={{{unit}}}, xlabel style={{font=\\footnotesize}},"
                 " xmajorgrids, grid style={gray!25}, ytick style={draw=none},"
                 " nodes near coords, point meta=explicit symbolic,"
                 " every node near coord/.append style={font=\\scriptsize, anchor=west}]")
        for style in ("cpuone", "cpuall", "gpu"):
            T.append(f"\\addplot[bar shift=0pt, draw=black!60, fill={style}] coordinates {{")
            for i, (lab, rate, st) in enumerate(b):
                if st == style:
                    T.append(f"  ({rate:.6g},{i}) [{fmt(rate)}]")
            T.append("};")
        T.append("\\end{axis}")
        T.append("\\end{tikzpicture}")
        open(os.path.join(HERE, f"fig_{kern}.tex"), "w").write("\n".join(T) + "\n")

        # table: seconds and rate for every device configuration
        R = ["% generated by data/aggregate.py -- do not edit",
             "\\begin{tabular}{llrrr}", "\\toprule",
             f"Machine & Configuration & Time & {unit} & vs.\\ 1 thread \\\\", "\\midrule"]
        for key, _, label, allt in CPUS:
            r1 = get(key, "cpu", kern, "cpu", 1)
            for th in (1, allt):
                r = get(key, "cpu", kern, "cpu", th)
                if r:
                    lab2 = "A725 core (GB10)" if (key == "gb10" and th == 1) else label
                    R.append(f"{lab2} & {th} thread{'s' if th > 1 else ''} & {fmt_time(r['seconds'])} & "
                             f"{fmt(r['work'] / r['seconds'] / div)} & {fmt(r1['seconds'] / r['seconds'])}$\\times$ \\\\")
        R.append("\\midrule")
        host = {"k600": "xeon", "tx2": "tx2", "gb10": "gb10"}
        for key, _, label in GPUS:
            for v, suffix in (("gpu", ""), ("gpu_tiled", ", tiled"), ("gpu_cublas", ", cuBLAS")):
                r = get(key, "gpu", kern, v, 0)
                if r:
                    r1 = get(host[key], "cpu", kern, "cpu", 1)
                    sp = (r1["seconds"] * (r["work"] / r1["work"]) / r["seconds"]) if r1 else 0
                    R.append(f"{label} & CUDA{suffix} & {fmt_time(r['seconds'])} & "
                             f"{fmt(r['work'] / r['seconds'] / div)} & {fmt(sp)}$\\times$ \\\\")
        R += ["\\bottomrule", "\\end{tabular}"]
        open(os.path.join(HERE, f"tab_{kern}.tex"), "w").write("\n".join(R) + "\n")

    # ------------------------------------------------- overall time matrix
    cols = [("mac", "cpu", 1), ("mac", "cpu", 8), ("xeon", "cpu", 1), ("xeon", "cpu", 24),
            ("tx2", "cpu", 1), ("tx2", "cpu", 4), ("gb10", "cpu", 1), ("gb10", "cpu", 20),
            ("k600", "gpu", 0), ("tx2", "gpu", 0), ("gb10", "gpu", 0)]
    R = ["% generated by data/aggregate.py -- do not edit",
         "\\begin{tabular}{l" + "r" * len(cols) + "}", "\\toprule",
         " & \\multicolumn{2}{c}{Core i9} & \\multicolumn{2}{c}{Xeon} & \\multicolumn{2}{c}{TX2 A57}"
         " & \\multicolumn{2}{c}{GB10 CPU} & K600 & TX2 & GB10 \\\\",
         "Kernel & 1 & 8 & 1 & 24 & 1 & 4 & 1 & 20 & GPU & GPU & GPU \\\\", "\\midrule"]
    for kern in KERNELS:
        cells = []
        for d, kd, th in cols:
            r = get(d, kd, kern, "cpu" if kd == "cpu" else "gpu", th)
            cells.append(fmt(r["seconds"] * 1e3) if r else "--")
        R.append(kern + " & " + " & ".join(cells) + " \\\\")
    R += ["\\bottomrule", "\\end{tabular}"]
    open(os.path.join(HERE, "tab_all_ms.tex"), "w").write("\n".join(R) + "\n")

    # -------------------------------------- GB10 GPU speed-up over the rest
    T = ["% generated by data/aggregate.py -- do not edit", "\\begin{tikzpicture}",
         "\\begin{axis}[ybar, ymode=log, log origin=infty, width=\\textwidth, height=7.2cm,"
         " bar width=4.2pt, symbolic x coords={" + ",".join(KERNELS) + "}, xtick=data,"
         " xticklabel style={font=\\footnotesize, rotate=40, anchor=east},"
         " ylabel={GB10 GPU speed-up}, ylabel style={font=\\footnotesize}, ymajorgrids,"
         " grid style={gray!25}, ymin=0.5, legend style={font=\\scriptsize, at={(0.5,1.03)},"
         " anchor=south, legend columns=4}, enlarge x limits=0.05]"]
    series = [("gb10", "cpu", 1, "GB10 CPU, 1 thread", "cpuone"),
              ("gb10", "cpu", 20, "GB10 CPU, 20 threads", "cpuall"),
              ("xeon", "cpu", 24, "Xeon, 24 threads", "xeonc"),
              ("tx2", "gpu", 0, "Tegra X2 GPU", "gpu")]
    ratios = {}
    for d, kd, th, lab, style in series:
        T.append(f"\\addplot[draw=black!60, fill={style}] coordinates {{")
        for kern in KERNELS:
            g = get("gb10", "gpu", kern, "gpu", 0)
            r = get(d, kd, kern, "cpu" if kd == "cpu" else "gpu", th)
            if g and r:
                ratios[(kern, lab)] = r["seconds"] / g["seconds"]
                T.append(f"  ({kern},{r['seconds'] / g['seconds']:.4g})")
        T.append("};")
        T.append(f"\\addlegendentry{{{lab}}}")
    T += ["\\end{axis}", "\\end{tikzpicture}"]
    open(os.path.join(HERE, "fig_gb10_speedup.tex"), "w").write("\n".join(T) + "\n")
    R = ["% generated by data/aggregate.py -- do not edit", "\\begin{tabular}{lrrrr}", "\\toprule",
         "Kernel & " + " & ".join(s[3] for s in series) + " \\\\", "\\midrule"]
    for kern in KERNELS:
        R.append(kern + " & " + " & ".join(
            (fmt(ratios[(kern, s[3])]) + "$\\times$") if (kern, s[3]) in ratios else "--" for s in series) + " \\\\")
    R += ["\\bottomrule", "\\end{tabular}"]
    open(os.path.join(HERE, "tab_gb10_speedup.tex"), "w").write("\n".join(R) + "\n")

    # ----------------------------------------------------- thread scaling
    marks = {"mac": "square*", "xeon": "triangle*", "tx2": "diamond*", "gb10": "*"}
    for kern in ("triad", "matmul", "fplan", "merit"):
        T = ["% generated by data/aggregate.py -- do not edit", "\\begin{tikzpicture}",
             "\\begin{axis}[xmode=log, ymode=log, log basis x=2, log basis y=2, width=0.62\\textwidth,"
             " height=6.2cm, xlabel={threads}, ylabel={speed-up over 1 thread},"
             " label style={font=\\footnotesize}, tick label style={font=\\footnotesize},"
             " xtick={1,2,4,8,16,32}, xticklabels={1,2,4,8,16,32}, ytick={1,2,4,8,16,32},"
             " yticklabels={1,2,4,8,16,32}, grid=major, grid style={gray!25},"
             " legend style={font=\\scriptsize}, legend pos=north west, xmin=0.9, xmax=56, ymin=0.7, ymax=40]",
             "\\addplot[black!40, dashed, domain=1:48, samples=2] {x};", "\\addlegendentry{ideal}"]
        for i, (key, _, label, allt) in enumerate(CPUS):
            ths = sorted(th for (d, kd, kn, v, th) in data if d == key and kd == "cpu" and kn == kern)
            if not ths:
                continue
            t1 = get(key, "cpu", kern, "cpu", 1)["seconds"]
            T.append(f"\\addplot[mark={marks[key]}, thick, color=series{i + 1}] coordinates {{" + " ".join(
                f"({th},{t1 / get(key, 'cpu', kern, 'cpu', th)['seconds']:.4g})" for th in ths) + "};")
            T.append(f"\\addlegendentry{{{label}}}")
        T += ["\\end{axis}", "\\end{tikzpicture}"]
        open(os.path.join(HERE, f"fig_scaling_{kern}.tex"), "w").write("\n".join(T) + "\n")

    # --------------------------------------------------------- GB10 at scale
    if scale:
        R = ["% generated by data/aggregate.py -- do not edit", "\\begin{tabular}{lrrrrr}", "\\toprule",
             "Kernel & Size & 20 CPU threads & GB10 GPU & Rate (GPU) & Speed-up \\\\", "\\midrule"]
        for kern, (title, div, unit, ch) in KERNELS.items():
            for v, suffix in (("gpu", ""), ("gpu_cublas", " (cuBLAS)")):
                g = scale.get(("gpu", kern, v))
                c = scale.get(("cpu", kern, "cpu"))
                if not g:
                    continue
                size = f"{g['n']:.0f}"
                lg = g["n"] and (g["n"]).bit_length() if isinstance(g["n"], int) else None
                import math
                l2 = math.log2(g["n"])
                if g["n"] > 4096 and abs(l2 - round(l2)) < 1e-9:
                    size = f"$2^{{{int(round(l2))}}}$"
                ct = fmt_time(c["seconds"]) if c else "--"
                sp = fmt(c["seconds"] / g["seconds"]) + "$\\times$" if c else "--"
                R.append(f"{kern}{suffix} & {size} & {ct} & {fmt_time(g['seconds'])} & "
                         f"{fmt(g['work'] / g['seconds'] / div)} {unit} & {sp} \\\\")
        R += ["\\bottomrule", "\\end{tabular}"]
        open(os.path.join(HERE, "tab_scale.tex"), "w").write("\n".join(R) + "\n")

    # ------------------------------------------------------- misc GPU table
    R = ["% generated by data/aggregate.py -- do not edit", "\\begin{tabular}{lrrr}", "\\toprule",
         "Measurement & Quadro K600 & Tegra X2 & GB10 \\\\", "\\midrule"]

    def row(name, kn, f):
        cells = []
        for key, _, _ in GPUS:
            r = get(key, "gpu", kn, "gpu", 0)
            cells.append(f(r) if r else "--")
        R.append(name + " & " + " & ".join(cells) + " \\\\")
    row("Triad on the device (GB/s)", "triad", lambda r: fmt(r["work"] / r["seconds"] / 1e9))
    row("Host to device copy (GB/s)", "h2d", lambda r: fmt(r["work"] / r["seconds"] / 1e9))
    row("Device to host copy (GB/s)", "d2h", lambda r: fmt(r["work"] / r["seconds"] / 1e9))
    row("Launch + synchronise ($\\mu$s)", "launch_sync", lambda r: fmt(r["seconds"] / r["work"] * 1e6))
    row("Launch, queued ($\\mu$s)", "launch_queue", lambda r: fmt(r["seconds"] / r["work"] * 1e6))
    R += ["\\bottomrule", "\\end{tabular}"]
    open(os.path.join(HERE, "tab_gpu_misc.tex"), "w").write("\n".join(R) + "\n")

    R = ["% generated by data/aggregate.py -- do not edit", "\\begin{tabular}{lrrrr}", "\\toprule",
         "Machine & Triad, 1 thread & Triad, all threads & \\texttt{memcpy} \\\\", "\\midrule"]
    R[1] = "\\begin{tabular}{lrrr}"
    for key, _, label, allt in CPUS:
        r1 = get(key, "cpu", "triad", "cpu", 1)
        ra = get(key, "cpu", "triad", "cpu", allt)
        m = get(key, "cpu", "memcpy", "cpu", 1)
        if r1 and ra and m:
            R.append(f"{label} & {fmt(r1['work'] / r1['seconds'] / 1e9)} & "
                     f"{fmt(ra['work'] / ra['seconds'] / 1e9)} ({allt}) & {fmt(m['work'] / m['seconds'] / 1e9)} \\\\")
    R += ["\\bottomrule", "\\end{tabular}"]
    open(os.path.join(HERE, "tab_cpu_bandwidth.tex"), "w").write("\n".join(R) + "\n")

    # ------------------------------------------------------------ checks
    R = ["% generated by data/aggregate.py -- do not edit", "\\begin{tabular}{lrrl}", "\\toprule",
         "Kernel & Runs compared & Relative spread & Arithmetic \\\\", "\\midrule"]
    kind_of = {"matmul": "single precision", "sar": "single precision", "pi": "double precision",
               "pdf": "single precision, binned", "triad": "double precision"}
    for kern, cnt, worst, ok in lines:
        sp = "0 (identical)" if worst == 0 else f"${worst:.1e}".replace("e-0", "\\times10^{-").replace("e-", "\\times10^{-") + "}$"
        R.append(f"{kern} & {cnt} & {sp} & {kind_of.get(kern, 'integer')} \\\\")
    R += ["\\bottomrule", "\\end{tabular}"]
    open(os.path.join(HERE, "tab_checks.tex"), "w").write("\n".join(R) + "\n")

    # ---------------------------- single-thread CPU speed relative to the A57
    T = ["% generated by data/aggregate.py -- do not edit", "\\begin{tikzpicture}",
         "\\begin{axis}[ybar, width=\\textwidth, height=6.6cm, bar width=4pt,"
         " symbolic x coords={" + ",".join(KERNELS) + "}, xtick=data,"
         " xticklabel style={font=\\footnotesize, rotate=40, anchor=east},"
         " ylabel={single-thread speed (Cortex-A57 = 1)}, ylabel style={font=\\footnotesize}, ymajorgrids,"
         " grid style={gray!25}, ymin=0, legend style={font=\\scriptsize, at={(0.5,1.03)},"
         " anchor=south, legend columns=4}, enlarge x limits=0.05]"]
    x925 = {r["kernel"]: r for r in parse(os.path.join(RAW, "spark_cpu_x925.txt"))}
    for key, lab, style in (("mac", "Core i9-9880H (loaded)", "cpuone"), ("xeon", "Xeon E5-2680 v3", "xeonc"),
                            ("gb10", "Cortex-A725 (GB10)", "gpu"), ("x925", "Cortex-X925 (GB10)", "cpuall")):
        T.append(f"\\addplot[draw=black!60, fill={style}] coordinates {{")
        for kern in KERNELS:
            a = get("tx2", "cpu", kern, "cpu", 1)
            r = x925.get(kern) if key == "x925" else get(key, "cpu", kern, "cpu", 1)
            if a and r:
                T.append(f"  ({kern},{a['seconds'] / r['seconds']:.4g})")
        T.append("};")
        T.append(f"\\addlegendentry{{{lab}}}")
    T += ["\\end{axis}", "\\end{tikzpicture}"]
    open(os.path.join(HERE, "fig_cpu_single.tex"), "w").write("\n".join(T) + "\n")

    # ------------------------------------------ GPU generations, K600 = 1
    T = ["% generated by data/aggregate.py -- do not edit", "\\begin{tikzpicture}",
         "\\begin{axis}[ybar, ymode=log, log origin=infty, width=\\textwidth, height=6.6cm, bar width=6pt,"
         " symbolic x coords={" + ",".join(KERNELS) + "}, xtick=data,"
         " xticklabel style={font=\\footnotesize, rotate=40, anchor=east},"
         " ylabel={GPU speed (Quadro K600 = 1)}, ylabel style={font=\\footnotesize}, ymajorgrids,"
         " grid style={gray!25}, ymin=0.8, legend style={font=\\scriptsize, at={(0.5,1.03)},"
         " anchor=south, legend columns=2}, enlarge x limits=0.05]"]
    gen = {}
    for key, lab, style in (("tx2", "Tegra X2 (2017, 256 cores)", "cpuall"), ("gb10", "GB10 (2025, 6144 cores)", "gpu")):
        T.append(f"\\addplot[draw=black!60, fill={style}] coordinates {{")
        for kern in KERNELS:
            a = get("k600", "gpu", kern, "gpu", 0)
            r = get(key, "gpu", kern, "gpu", 0)
            if a and r:
                ratio = (a["seconds"] / a["work"]) / (r["seconds"] / r["work"])
                gen[(kern, key)] = ratio
                T.append(f"  ({kern},{ratio:.4g})")
        T.append("};")
        T.append(f"\\addlegendentry{{{lab}}}")
    T += ["\\end{axis}", "\\end{tikzpicture}"]
    open(os.path.join(HERE, "fig_gpu_generations.tex"), "w").write("\n".join(T) + "\n")
    S.append("\n== GPU generations (rate ratio)")
    for kern in KERNELS:
        if (kern, "gb10") in gen:
            S.append(f"  {kern:8s} TX2/K600 {gen[(kern, 'tx2')]:.3g}  GB10/K600 {gen[(kern, 'gb10')]:.4g}  GB10/TX2 {gen[(kern, 'gb10')] / gen[(kern, 'tx2')]:.4g}")
    R = ["% generated by data/aggregate.py -- do not edit", "\\begin{tabular}{lrrrrr}", "\\toprule",
         "Kernel & A725 core & X925 core & X925/A725 & Xeon core & GPU / X925 core \\\\", "\\midrule"]
    S.append("\n== GB10 single thread: A725 core (cpu0, the 'threads=1' rows) vs X925 core (taskset -c 5)")
    for kern in KERNELS:
        a7 = get("gb10", "cpu", kern, "cpu", 1); x9 = x925.get(kern); xe = get("xeon", "cpu", kern, "cpu", 1)
        g = get("gb10", "gpu", kern, "gpu", 0)
        if a7 and x9:
            R.append(f"{kern} & {fmt_time(a7['seconds'])} & {fmt_time(x9['seconds'])} & {fmt(a7['seconds'] / x9['seconds'])}$\\times$ & "
                     f"{fmt_time(xe['seconds'])} & {fmt(x9['seconds'] / g['seconds'])}$\\times$ \\\\")
            S.append(f"  {kern:8s} A725 {a7['seconds']:.4f}  X925 {x9['seconds']:.4f}  ratio {a7['seconds'] / x9['seconds']:.3g}  xeon {xe['seconds']:.4f}  tx2/x925 {get('tx2', 'cpu', kern, 'cpu', 1)['seconds'] / x9['seconds']:.3g}  x925/gpu {x9['seconds'] / g['seconds']:.4g}")
    R += ["\\bottomrule", "\\end{tabular}"]
    open(os.path.join(HERE, "tab_x925.tex"), "w").write("\n".join(R) + "\n")
    S.append("\n== single-thread CPU speed relative to TX2 A57")
    for kern in KERNELS:
        a = get("tx2", "cpu", kern, "cpu", 1)
        S.append(f"  {kern:8s} " + "  ".join(f"{k} {a['seconds'] / get(k, 'cpu', kern, 'cpu', 1)['seconds']:.3g}" for k in ("mac", "xeon", "gb10")))
    open(os.path.join(HERE, "summary.txt"), "w").write("\n".join(S) + "\n")
    print("\n".join(S))
    if bad:
        print(f"*** {bad} kernels with mismatching checks")


if __name__ == "__main__":
    main()
