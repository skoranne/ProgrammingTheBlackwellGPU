"""bw04_test_layout.py : tests of bw04_cute_layout against the worked examples
of Cecka (CuTe Layout Representation and Algebra) and Carlisle et al.
(Categorical Foundations for CuTe Layouts), plus brute-force checks of the
defining properties.  Run:  python3 bw04_test_layout.py"""

import itertools
import random
import sys

from bw04_cute_layout import *

L = Layout
fails = 0
count = 0


def eq(name, got, want):
    global fails, count
    count += 1
    if got != want:
        fails += 1
        print(f"FAIL {name}: got {got!r}, want {want!r}")


# ---- Section 2: evaluation and coordinates (Cecka Fig. 2, Fig. 3)
eq("idx2crd 22 (4,8)", idx2crd(22, (4, 8)), (2, 5))
eq("idx2crd 22 hier", idx2crd(22, ((2, 2), (4, 2))), ((0, 1), (1, 1)))
eq("Fig3e L(22)", L(((2, 2), (4, 2)), ((1, 8), (2, 16)))(22), 26)
eq("Fig3e L(2,5)", L(((2, 2), (4, 2)), ((1, 8), (2, 16)))(2, 5), 26)
eq("Fig2 ((2,3),2) idx 9", idx2crd(9, ((2, 3), 2)), ((1, 1), 1))
eq("colmajor row 1", grid(L((4, 8), (1, 4)))[1], [1, 5, 9, 13, 17, 21, 25, 29])
eq("rowmajor row 2", grid(L((4, 8), (8, 1)))[2], list(range(16, 24)))
eq("interleave row 0", grid(L((4, (4, 2)), (4, (1, 16))))[0], [0, 1, 2, 3, 16, 17, 18, 19])
eq("mixed row 1", grid(L(((2, 2), (4, 2)), ((1, 8), (2, 16))))[1],
   [1, 3, 5, 7, 17, 19, 21, 23])
eq("broadcast row 2", grid(L(((2, 2), (2, 4)), ((0, 2), (0, 4))))[2],
   [2, 2, 6, 6, 10, 10, 14, 14])
eq("size/cosize", (L((4, 8), (1, 5)).size(), L((4, 8), (1, 5)).cosize()), (32, 39))
eq("rank/depth", (L((4, (3, 2)), (2, (8, 1))).rank(), L((4, (3, 2)), (2, (8, 1))).depth()), (2, 2))
# slicing example of Fig. 5: A(2,_) has offset 8
A5 = L(((3, 2), ((2, 3), 2)), ((4, 1), ((2, 15), 100)))
eq("Fig5 A(2,0)", A5(2, 0), 8)
eq("Fig5 A(_,5) offset", A5(0, 5), 32)

# ---- Section 3.2: coalesce
eq("coalesce (2,(1,6)):(1,(6,2))", coalesce(L((2, (1, 6)), (1, (6, 2)))), L(12, 1))
eq("coalesce bymode", coalesce(L((2, (1, 6)), (1, (6, 2))), (1, 1)), L((2, 6), (1, 2)))
eq("coalesce ((4,3),5)", coalesce(L(((4, 3), 5), ((15, 1), 3))), L((4, 15), (15, 1)))
eq("coalesce (4,(3,5)) bymode", coalesce(L((4, (3, 5)), (15, (1, 3))), (1, 1)),
   L((4, 15), (15, 1)))
eq("coalesce Colfax", coalesce(L(((2, 2), (2, 2), (5, 5)), ((1, 2), (16, 32), (64, 640)))),
   L((4, 20, 5), (1, 16, 640)))

# ---- Section 3.3: composition
eq("7:11 o 3:4", composition(L(7, 11), L(3, 4)), L(3, 44))
eq("7:11 o (3,5):(6,3)", composition(L(7, 11), L((3, 5), (6, 3))), L((3, 5), (66, 33)))
eq("divide-out/keep", composition(L((4, 6, 8, 10), (2, 3, 5, 7)), L(6, 12)), L((2, 3), (9, 5)))
eq("apparent violation", composition(L((4, 2, 8), (3, 12, 97)), L(3, 3)), L(3, 9))
for name, A, B in [("stride viol", L((4, 6, 8), (2, 3, 5)), L(6, 3)),
                   ("shape viol", L((4, 6, 8), (2, 3, 5)), L(6, 1)),
                   ("trunc viol", L((4, 2, 8), (3, 12, 97)), L(4, 3)),
                   ("coal viol", L((4, 2, 8), (3, 15, 97)), L(3, 3))]:
    count += 1
    try:
        composition(A, B)
        fails += 1
        print("FAIL", name, "should raise")
    except CompositionError:
        pass
# non-associativity example
eq("assoc left", composition(L((5, 3), (1, 7)), composition(L(4, 1), L(2, 5))), L(2, 7))
eq("assoc right", composition(composition(L((5, 3), (1, 7)), L(4, 1)), L(2, 5)), L(2, 5))
# Table 4: data layouts composed with the Ampere FP64 C TV layout
TV = L(((4, 8), 2), ((16, 1), 8))
eq("T4 colmajor", composition(L((8, 8), (1, 8)), TV), L(((4, 8), 2), ((16, 1), 8)))
eq("T4 rowmajor", composition(L((8, 8), (8, 1)), TV), L(((4, 8), 2), ((2, 8), 1)))
eq("T4 padded", composition(L((8, 8), (1, 9)), TV), L(((4, 8), 2), ((18, 1), 9)))
eq("T4 interleaved", composition(L(((4, 2), (2, 4)), ((2, 16), (1, 8))), TV),
   L(((4, (4, 2)), 2), ((8, (2, 16)), 1)))
# Colfax examples (their B o A is our composition(B, A))
eq("Colfax 1.4", composition(L((8, 64), (64, 1)), L(((4, 4), 4), ((16, 1), 4))),
   L(((4, 4), (2, 2)), ((2, 64), (256, 1))))
eq("Colfax 4.1.4.2", coalesce(composition(L((12, 3, 6), (1, 72, 12)), L((6, 6), (6, 1))), (1, 1)),
   coalesce(L(((2, 3), 6), ((6, 72), 1)), (1, 1)))
eq("Colfax 4.1.4.3", composition(L((16, 16), (16, 1)), L((8, 8), (8, 1))),
   L(((2, 4), 8), ((128, 1), 16)))
# tilers (Sec 3.3.5): <4:1, 8:1> takes the top-left 4x8 block
eq("tiler <4,8>", composition(L((8, 16), (20, 1)), (4, 8)), L((4, 8), (20, 1)))
eq("tiler <4:2,8:2>", composition(L((8, 16), (20, 1)), (L(4, 2), L(8, 2))), L((4, 8), (40, 2)))

# ---- Section 3.4: inverses (Tables 5, 6)
for Lx, want in [(L((4, 8), (1, 4)), L(32, 1)),
                 (L((4, 8), (8, 1)), L((8, 4), (4, 1))),
                 (L((3, 7, 5), (5, 15, 1)), L((5, 21), (21, 1))),
                 (L((4, 8), (1, 5)), L(4, 1)),
                 (L((4, (4, 2)), (4, (1, 16))), L((4, 4, 2), (4, 1, 16))),
                 (L(((2, 2), (4, 2)), ((1, 8), (2, 16))), L((2, 4, 2, 2), (1, 4, 2, 16)))]:
    eq(f"right_inverse {Lx}", right_inverse(Lx), want)
    R = right_inverse(Lx)
    eq(f"L(R(k))=k {Lx}", [Lx(R(k)) for k in range(R.size())], list(range(R.size())))
eq("left_inverse (4,8):(1,5)", left_inverse(L((4, 8), (1, 5))), L((5, 8), (1, 4)))
Li = left_inverse(L((4, 8), (1, 5)))
eq("P(L(i))=i", [Li(L((4, 8), (1, 5))(i)) for i in range(32)], list(range(32)))
eq("left_inverse rowmajor", left_inverse(L((4, 8), (8, 1))), L((8, 4), (4, 1)))

# ---- Section 3.5: complement (Table 7) with the size-1 default
for Lx, want in [(L((4, 8), (1, 4)), L(1, 32)),
                 (L((4, 8), (8, 1)), L(1, 32)),
                 (L((4, (4, 2)), (4, (1, 16))), L(1, 32)),
                 (L((4, 8), (1, 5)), L(1, 40)),
                 (L((4, 8), (1, 8)), L(2, 4)),          # = (2,1):(4,64) coalesced
                 (L(((2, 2), (2, 4)), ((0, 1), (0, 2))), L(1, 8)),
                 (L(((2, 2), (2, 4)), ((0, 2), (0, 4))), L(2, 1))]:   # (2,1):(1,16)
    eq(f"complement {Lx}", complement(Lx), want)
eq("complement (4,8):(1,8) raw", complement_uncoalesced(L((4, 8), (1, 8))),
   L((1, 2, 1), (1, 4, 64)))
eq("Colfax complement", complement(L(((2, 2), (2, 2)), ((8, 2), (64, 256))), 4096),
   L((2, 2, 4, 2, 8), (1, 4, 16, 128, 512)))
for Lx, N in [(L((4, 8), (1, 8)), 256), (L((2, 3), (3, 12)), 72), (L(4, 2), 24)]:
    count += 1
    if not check_complement(Lx, complement(Lx, N), N):
        fails += 1
        print("FAIL complement property", Lx, N)

# ---- Section 3.5.1: logical product, blocked / raked (Figs. 10, 11)
eq("product 1", logical_product(L((3, 4), (4, 1)), L((2, 5), (1, 2))),
   L(((3, 4), (2, 5)), ((4, 1), (12, 24))))
eq("product 2", logical_product(L((4, 8), (20, 2)), L((3, 2), (2, 1))),
   L(((4, 8), (3, 2)), ((20, 2), (80, 1))))
BP = blocked_product(L((3, 4), (4, 1)), L((2, 5), (1, 2)))
eq("blocked", BP, L(((3, 2), (4, 5)), ((4, 12), (1, 24))))
eq("blocked Fig10 row 1", grid(BP)[1][:8], [4, 5, 6, 7, 28, 29, 30, 31])
RP = raked_product(L((3, 4), (4, 1)), L((2, 5), (1, 2)))
eq("raked", RP, L(((2, 3), (5, 4)), ((12, 4), (24, 1))))
eq("raked Fig11 row 2", grid(RP)[2][:6], [4, 28, 52, 76, 100, 5])

# ---- Section 3.5.2: logical divide, zipped divide
eq("24:3 / 8:3", logical_divide(L(24, 3), L(8, 3)), L((8, 3), (9, 3)))
eq("(6,2,2) / 8:3", logical_divide(L((6, 2, 2), (2, 1, 20)), L(8, 3)),
   L(((2, 2, 2), 3), ((6, 1, 20), 2)))
eq("bymode divide", logical_divide(L((8, 16), (20, 1)), (4, L(8, 2))),
   L(((4, 2), (8, 2)), ((20, 80), (2, 1))))
eq("zipped divide", zipped_divide(L((8, 16), (20, 1)), (4, L(8, 2))),
   L(((4, 8), (2, 2)), ((20, 2), (80, 1))))
eq("Colfax divide", logical_divide(L((64, 32), (32, 1)), L((4, 4), (1, 64))),
   L(((4, 4), (16, 8)), ((32, 1), (128, 4))))
eq("Colfax intro Lcol/T", logical_divide(L((4, 8), (1, 4)), L((2, 2), (1, 4))),
   L(((2, 2), (2, 4)), ((1, 4), (2, 8))))
eq("tiled divide", tiled_divide(L((8, 16), (20, 1)), (4, 8)),
   L(((4, 8), 2, 2), ((20, 1), 80, 8)))

# ---- swizzle (Cecka Fig. 4c is a binary-stride layout; here CuTe Swizzle)
sw = Swizzle(3, 0, 3)
eq("Sw<3,0,3> row 1", [sw(8 + c) for c in range(8)], [9, 8, 11, 10, 13, 12, 15, 14])

# ---- random brute-force checks of composition and divide
random.seed(4)
ok = 0
for trial in range(4000):
    r = random.choice([1, 2, 3])
    shp = tuple(random.choice([1, 2, 3, 4, 8]) for _ in range(r))
    strd = tuple(random.choice([0, 1, 2, 4, 8, 16, 3]) for _ in range(r))
    A = L(shp, strd)
    s = random.choice([1, 2, 3, 4, 6, 8, 16])
    d = random.choice([0, 1, 2, 3, 4, 8])
    B = L(s, d)
    try:
        R = composition(A, B)
    except CompositionError:
        continue
    count += 1
    # the composition must agree with A(B(i)) wherever B stays inside A
    good = all(R(i) == A(B(i)) for i in range(s) if B(i) < A.size())
    if not good:
        fails += 1
        print("FAIL random composition", A, B, R)
    ok += 1
print(f"{count} checks, {fails} failures ({ok} random compositions verified)")
sys.exit(1 if fails else 0)
