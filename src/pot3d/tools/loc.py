#!/usr/bin/env python3
"""loc.py POT3D_F90 -- code-size table: non-blank, non-comment lines of the Fortran routines that
the Julia and NESL ports cover, the whole upstream pot3d.F90, and the ports in this directory."""
import os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROUTINES = ["genmesh", "map_xi_to_c", "map_c_to_xi", "fold", "set_global_mesh", "set_local_mesh_r",
            "set_local_mesh_tp", "set_validation_flux", "potfld", "solve", "cgsolve", "ernorm",
            "load_matrix_pot3d_solve", "load_preconditioner_pot3d_solve", "ax", "prec_inv",
            "unpack_scalar", "delsq", "set_boundary_points", "seam_hhh", "cgdot", "getb",
            "magnetic_energy"]

def code_lines(lines, comment):
    return [l for l in lines if l.strip() and not re.match(comment, l.strip())]

def fortran(path):
    src = open(path).read().split("\n")
    allc = code_lines(src, r"^!")
    # the part of each routine before its first `use`/declaration is mostly comments anyway
    sub = 0; cur = None
    for l in src:
        m = re.match(r"\s*(?:real\(r_typ\)\s+)?(subroutine|function)\s+(\w+)", l, re.I)
        if m:
            cur = m.group(2).lower() if m.group(2).lower() in ROUTINES else None
            # prec_inv appears twice (interface + body); count bodies only once below
        if cur and l.strip() and not l.strip().startswith("!") and not l.strip().startswith("write") \
                and not l.strip().startswith("FLUSH"):
            sub += 1
        if re.match(r"\s*end (subroutine|function)", l, re.I):
            cur = None
    return len(allc), sub

def nesl(path):
    s = re.sub(r"%.*?%", "", open(path).read(), flags=re.S)
    return len([l for l in s.split("\n") if l.strip()])

def jl(path):
    s = re.sub(r'"""[\s\S]*?"""', "", open(path).read())
    return len(code_lines(s.split("\n"), r"^#"))

f_all, f_sub = fortran(sys.argv[1])
print(f"| upstream pot3d.F90 (whole file, incl. MPI, I/O, ILU0, decomposition) | {f_all} |")
print(f"| pot3d.F90, the {len(ROUTINES)} routines ported here (no write/FLUSH lines) | {f_sub} |")
for name, fn in [("pot3d.jl (Julia port, CPU)", jl), ("pot3d_cuda.jl (CUDA.jl backend)", jl),
                 ("pot3d.nesl (NESL port)", nesl), ("pot3d_nesljl.jl (@nesl PCG core)", jl)]:
    p = os.path.join(HERE, "..", name.split()[0])
    print(f"| {name} | {fn(p)} |")
vc = os.path.join(HERE, "..", "pot3d.vc")
print(f"| pot3d.vc (generated VCODE, instructions) | {len([l for l in open(vc) if l.strip() and not l.startswith('{')])} |")
