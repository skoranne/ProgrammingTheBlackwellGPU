#!/usr/bin/env python3
"""gold_tag.py <out.txt> <err.txt> : add build=<program> to RESULT lines of a
run made before run_gold.sh tagged its output, using the '# label cmd' lines
of the error stream (a command whose check text is missing printed no RESULT)."""
import re, sys
out, err = sys.argv[1], sys.argv[2]
res = [l for l in open(out) if l.startswith("RESULT")]
cmds, cur = [], None
for l in open(err):
    if l.startswith("# "):
        cur = [l.split()[2], False]; cmds.append(cur)
    elif cur and "three-valued" in l:
        cur[1] = True
ok = [c[0] for c in cmds if c[1]]
assert len(ok) == len(res), (len(ok), len(res))
for prog, l in zip(ok, res):
    tag = {"./bin/gold_gpu": "gold_gpu", "./bin/gold_cpu": "gold_cpu", "./bin/gold_stdpar_gpu": "gold_stdpar_gpu",
           "./bin/gold_stdpar_mc": "gold_stdpar_mc", "./bin/gold_f_gpu": "gold_f_gpu", "./bin/gold_f_mc": "gold_f_mc",
           "./bin/gold_gf": "gold_gf"}.get(prog)
    if tag is None:
        tag = "julia_gpu" if "variant=gpu" in l else "julia_cpu"
    print(l.replace("RESULT ", f"RESULT build={tag} ", 1), end="")
