# gates.py: write qcommon.random_layers(n, depth) as a gate file for sv_cpu.c
#   python gates.py N DEPTH out.txt
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from qcommon import random_layers

n, depth, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
_, gates = random_layers(n, depth)
with open(out, "w") as f:
    f.write(f"{n} {len(gates)}\n")
    for g in gates:
        if g[0] == "u":
            m = g[2].reshape(-1)
            f.write("u %d %s\n" % (g[1], " ".join("%.17g %.17g" % (z.real, z.imag) for z in m)))
        else:
            f.write("cx %d %d\n" % (g[1], g[2]))
