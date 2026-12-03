"""bw04_banks.py : predict shared-memory wavefronts per warp instruction from a
CuTe layout, for the accesses measured with Nsight Compute in the chapter.
Model: 32 banks of 4 bytes; a warp access needs as many wavefronts as the
largest number of *distinct* 4-byte words that fall into one bank (lanes
reading the same word are served by a broadcast)."""

from bw04_cute_layout import Layout, ComposedLayout, Swizzle

L = Layout


def wavefronts(addr_of_lane):
    banks = {}
    for lane in range(32):
        a = addr_of_lane(lane)
        banks.setdefault(a % 32, set()).add(a)
    return max(len(s) for s in banks.values())


rowm = L((32, 32), (32, 1))
padd = L((32, 32), (33, 1))
swz = ComposedLayout(Swizzle(5, 0, 5), rowm)
print("transpose, 32x8 threads, warp = 32 lanes tx with fixed r (r = 3 shown)")
for name, S in [("row-major (32,32):(32,1)", rowm), ("padded (32,32):(33,1)", padd),
                ("Swizzle<5,0,5> o (32,32):(32,1)", swz)]:
    st = wavefronts(lambda tx: S((3, tx)))       # sT(r, tx) = ...
    ld = wavefronts(lambda tx: S((tx, 3)))       # ... = sT(tx, r)
    print(f"  {name:<34} store {st:>2}  load {ld:>2}")

print("matmul.cpp mm_tiled, 16x16 threads, warp w = lanes (tx, ty) with ty = 2w + lane // 16")
sa = L((16, 16), (16, 1))
k = 5
print("  sa[ty][tx] = ... (store)      ", wavefronts(lambda l: sa((l // 16, l % 16))))
print("  ... = sa[ty][k]  (scalar load)", wavefronts(lambda l: sa((l // 16, k))))
print("  ... = sb[k][tx]               ", wavefronts(lambda l: sa((k, l % 16))))
print("gold_opt.cu v2: window word q of b, the same for every lane")
sb = L(33, 1)
print("  ... = sb[q]                   ", wavefronts(lambda l: sb(7)))
print("  staging sb[w] = D[j*W2 + w], lanes w = 0..31", wavefronts(lambda l: sb(l)))
