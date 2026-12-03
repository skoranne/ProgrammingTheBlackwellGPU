"""bw04_figdata.py : compute every layout grid drawn in the chapter with
bw04_cute_layout and write them as TeX macros (comma-separated lists for TikZ
\\foreach loops) to book/chapters/bw04_cute_data.tex.
Each list entry is  value/class  (class selects a fill colour, 0 = none).
Run from src/bw:  python3 bw04_figdata.py"""

import os
from bw04_cute_layout import *

L = Layout
out = []


def emit(name, entries):
    out.append("\\def\\bwd%s{%s}" % (name, ",".join(entries)))


def vals(Lx, rows, cols, cls=None):
    g = grid(Lx, rows, cols)
    return [f"{g[m][n]}/{cls(m, n, g[m][n]) if cls else 0}"
            for m in range(rows) for n in range(cols)]


# ---- Fig: six 4x8 layouts of Cecka Fig. 3 (class: 1 for offsets 0..7 to show order)
six = {
    "ColMajor": L((4, 8), (1, 4)),
    "RowMajor": L((4, 8), (8, 1)),
    "Padded": L((4, 8), (1, 5)),
    "Interleave": L((4, (4, 2)), (4, (1, 16))),
    "Mixed": L(((2, 2), (4, 2)), ((1, 8), (2, 16))),
    "Broadcast": L(((2, 2), (2, 4)), ((0, 2), (0, 4))),
}
for k, Lx in six.items():
    emit(k, vals(Lx, 4, 8, lambda m, n, v: 1 if v < 8 else 0))

# ---- Fig: coordinate sets of ((2,3),2): cell (i) shows i, 2D and natural coordinate
S = ((2, 3), 2)
ent = []
for n in range(2):
    for m in range(6):
        pass
for m in range(6):
    for n in range(2):
        i = m + 6 * n
        nat = idx2crd(i, S)
        ent.append("{%d}/{(%d,%d)}/{((%d,%d),%d)}" % (i, m, n, nat[0][0], nat[0][1], nat[1]))
emit("Coords", ent)

# ---- Fig: the 6x12 tensor of Cecka Fig. 5 and three slices (class = slice id)
A5 = L(((3, 2), ((2, 3), 2)), ((4, 1), ((2, 15), 100)))
g5 = grid(A5, 6, 12)


def in_slice(m, n, pat):
    cm, cn = idx2crd(m, (3, 2)), idx2crd(n, ((2, 3), 2))
    return pat(cm, cn)


slices = {
    "SliceRow": lambda cm, cn: cm == (2, 0),                         # A(2,_)
    "SliceSub": lambda cm, cn: cm[0] == 1 and cn[0][0] == 0,          # A((1,_),((0,_),_)) hmm
    "SliceMix": lambda cm, cn: cm[1] == 0 and cn[0][0] == 0 and cn[1] == 1,   # A((_,0),((0,_),1))
}
emit("SliceAll", [f"{g5[m][n]}/{(1 if in_slice(m, n, slices['SliceRow']) else 0) + (2 if in_slice(m, n, slices['SliceMix']) else 0)}"
                  for m in range(6) for n in range(12)])

# ---- Fig: coalesce
emit("CoalA", vals(L((2, (1, 6)), (1, (6, 2))), 2, 6))
emit("CoalB", vals(L(((4, 3), 5), ((15, 1), 3)), 12, 5))
emit("CoalBc", vals(L((4, 15), (15, 1)), 4, 15))

# ---- Fig: composition with the Ampere FP64 C TV layout: (thread, value) per cell
TV = L(((4, 8), 2), ((16, 1), 8))
cell = {}
for t in range(32):
    for v in range(2):
        c = TV((t, v))
        cell[(c % 8, c // 8)] = (t, v)
emit("TVC", ["{%d}/{%d}/%d" % (cell[(m, n)][0], cell[(m, n)][1], cell[(m, n)][0] % 4)
             for m in range(8) for n in range(8)])
R = composition(L((8, 8), (8, 1)), TV)
# offsets of the 8x8 row-major data seen by thread t, values v, as a 32x2 table
emit("TVRow", ["%d/%d" % (R((t, v)), t % 4) for t in range(32) for v in range(2)])

# ---- Fig: tilers on an 8x16 layout (8,16):(20,1) : classes for <4,8> and <4:2,8:2>
A8 = L((8, 16), (20, 1))
T1 = composition(A8, (4, 8))
T2 = composition(A8, (L(4, 2), L(8, 2)))
s1, s2 = set(T1.image()), set(T2.image())
emit("TilerA", vals(A8, 8, 16, lambda m, n, v: 1 if v in s1 else 0))
emit("TilerB", vals(A8, 8, 16, lambda m, n, v: 2 if v in s2 else 0))

# ---- Fig: logical divide (Colfax intro) Lcol / T, class = tile id
Lcol = L((4, 8), (1, 4))
D = logical_divide(Lcol, L((2, 2), (1, 4)))           # ((2,2),(2,4)):((1,4),(2,8))
tile_of = {}
for t in range(8):
    for e in range(4):
        tile_of[D((e, t))] = t
emit("DivCol", vals(Lcol, 4, 8, lambda m, n, v: 1 + tile_of[v] % 7))
emit("DivRes", vals(D, 4, 8, lambda m, n, v: 1 + tile_of[v] % 7))

# ---- Fig: zipped divide of (8,16):(20,1) by <4, 8:2>: class = tile (grid) index
Z = zipped_divide(A8, (4, L(8, 2)))                     # ((4,8),(2,2)):((20,2),(80,1))
tid = {}
for g in range(4):
    for e in range(32):
        tid[Z((e, g))] = g
emit("Zip", vals(A8, 8, 16, lambda m, n, v: 1 + tid[v]))

# ---- Fig: blocked and raked products (Cecka Figs. 10, 11): class = tile id
tile, grd = L((3, 4), (4, 1)), L((2, 5), (1, 2))
for name, P in [("Blocked", blocked_product(tile, grd)), ("Raked", raked_product(tile, grd))]:
    emit(name, vals(P, 6, 20, lambda m, n, v: 1 + (v // 12) % 7 if True else 0))

# ---- Fig: complement number line: L=(2,2):(1,6), N=24
Lc = L((2, 2), (1, 6))
Cc = complement(Lc, 24)                                 # (3,2):(2,12)
full = make_layout(Lc, Cc)
which = {}
for j in range(Cc.size()):
    for i in range(Lc.size()):
        which[full((i, j))] = j
emit("Compl", ["%d/%d" % (k, which[k]) for k in range(24)])

# ---- Fig: vectorization (Cecka Fig. 8a): source and destination 4x4
src, dst = L((4, 4), (1, 4)), L(((2, 2), 4), ((1, 8), 2))
emit("VecSrc", vals(src, 4, 4, lambda m, n, v: 1 if (m, n) in [(0, 0), (1, 0)] else 0))
emit("VecDst", vals(dst, 4, 4, lambda m, n, v: 1 if (m, n) in [(0, 0), (1, 0)] else 0))
src2, dst2 = L(((2, 2), (2, 2)), ((8, 2), (4, 1))), L(((2, 2), (2, 2)), ((4, 2), (8, 1)))
emit("VecSrcB", vals(src2, 4, 4, lambda m, n, v: 1 if v < 4 else 0))
emit("VecDstB", vals(dst2, 4, 4, lambda m, n, v: 1 if v < 4 else 0))

# ---- Fig: swizzle: 8x8 floats, row-major vs Swizzle<3,0,3>; class = bank % 8 + 1
rowm8 = L((8, 8), (8, 1))
sw = ComposedLayout(Swizzle(3, 0, 3), rowm8)
emit("SwPlain", ["%d/%d" % (rowm8((m, n)), rowm8((m, n)) % 8 + 1) for m in range(8) for n in range(8)])
emit("SwXor", ["%d/%d" % (sw((m, n)), sw((m, n)) % 8 + 1) for m in range(8) for n in range(8)])

# ---- Fig: MMA m16n8k16 (f16) fragments: C 16x8 and A 16x16 as (T, V)
Cl = L(((4, 8), (2, 2)), ((32, 1), (16, 8)))              # SM80_16x8_Row, (T32,V4)->(M16,N8)
Al = L(((4, 8), (2, 2, 2)), ((32, 1), (16, 8, 128)))      # (T32,V8)->(M16,K16)
Bl = L(((4, 8), (2, 2)), ((16, 1), (8, 64)))              # (T32,V4)->(N8,K16)


def tv_cells(Lx, M):
    cells = {}
    T = product(Lx.shape[0])
    V = product(Lx.shape[1])
    for t in range(T):
        for v in range(V):
            c = Lx((t, v))
            cells[(c % M, c // M)] = (t, v)
    return cells


cC = tv_cells(Cl, 16)
emit("MmaC", ["{%d}/{%d}/%d" % (cC[(m, n)][0], cC[(m, n)][1], cC[(m, n)][0] % 4 + 1)
              for m in range(16) for n in range(8)])
cA = tv_cells(Al, 16)
emit("MmaA", ["{%d}/{%d}/%d" % (cA[(m, k)][0], cA[(m, k)][1], cA[(m, k)][0] % 4 + 1)
              for m in range(16) for k in range(16)])
cB = tv_cells(Bl, 8)
emit("MmaB", ["{%d}/{%d}/%d" % (cB[(n, k)][0], cB[(n, k)][1], cB[(n, k)][0] % 4 + 1)
              for n in range(8) for k in range(16)])
assert len(cC) == 128 and len(cA) == 256 and len(cB) == 128

# ---- Fig: matmul.cpp, n = 64: C tiled by <16,16>, block index per tile;
#      one 16x16 tile: thread index (tx + 16 ty) and the smem word sa[ty][tx]
n = 64
gC = L((n, n), (n, 1))
Zc = zipped_divide(gC, (16, 16))                         # ((16,16),(4,4)):((64,1),(1024,16))
blk = {}
for g in range(16):
    for e in range(256):
        blk[Zc((e, g))] = g
emit("MmGrid", ["%d/%d" % (blk[gC((m, c))], 0) for m in range(0, n, 16) for c in range(0, n, 16)])
tL = L((16, 16), (16, 1))       # (row, col) -> thread id
emit("MmThr", ["%d/%d" % (tL((m, c)), (tL((m, c)) // 32) % 7 + 1) for m in range(16) for c in range(16)])


# ---- Fig: identity (coordinate) tensor of a 10x10 matrix, zipped by <4,4>:
#      3x3 tiles of 4x4, the last row/column of tiles partly out of bounds
M = N = 10
ent = []
for m in range(12):
    for n in range(12):
        t = (m // 4) + 3 * (n // 4)
        oob = m >= M or n >= N
        ent.append("{%d,%d}/%d" % (m, n, 7 if oob else 1 + t % 6))
emit("Pred", ent)

# ---- Fig: B fragment of m16n8k16 as N x K (8 x 16)
emit("MmaBnk", ["{%d}/{%d}/%d" % (cB[(nn, k)][0], cB[(nn, k)][1], cB[(nn, k)][0] % 4 + 1)
                for nn in range(8) for k in range(16)])

# ---- Fig: the swizzle atom of sgemm_sm80.cu, Sw<3,3,3> o (8,(8,8)):(8,(1,64)) in halves.
#      Cell (m, j) = the 16-byte chunk of row m, k = 8j..8j+7; value = storage chunk
#      index (offset / 8), class = bank group (chunk mod 8) + 1
atom = Layout((8, (8, 8)), (8, (1, 64)))
swa = ComposedLayout(Swizzle(3, 3, 3), atom)
for name, f in [("AtomPlain", atom), ("AtomSw", swa)]:
    ent = []
    for m in range(8):
        for j in range(8):
            c = f((m, (0, j))) // 8
            ent.append("%d/%d" % (c, c % 8 + 1))
    emit(name, ent)
# store wavefronts of warp 0 of the 16x8 cp.async thread layout (16-byte units):
for name, f in [("plain", atom), ("swizzled", swa)]:
    groups = {}
    for t in range(32):
        m, j = t // 8, t % 8          # thread layout (16,8):(8,1): t = 8m + j
        c = f((m, (0, j))) // 8
        groups.setdefault(c % 8, set()).add(c)
    print("sgemm atom, cp.async warp 0, %s: max chunks per bank group = %d"
          % (name, max(len(v) for v in groups.values())))

# ---- write
path = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "book", "chapters",
                    "bw04_cute_data.tex")
with open(path, "w") as f:
    f.write("% generated by src/bw/bw04_figdata.py from bw04_cute_layout.py -- do not edit\n")
    f.write("\n".join(out) + "\n")
print("wrote", os.path.normpath(path), len(out), "lists")
# a few facts quoted in the text
print("TV o rowmajor =", R)
print("zipped_divide C by <16,16> =", Zc)
print("complement (2,2):(1,6) in 24 =", Cc)
print("divide Lcol/T =", D, " zipped A8 =", Z)
