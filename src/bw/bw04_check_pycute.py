"""bw04_check_pycute.py : compare bw04_cute_layout with CUTLASS's pycute.
Usage: python3 bw04_check_pycute.py <path to cutlass/python>
Random layouts (rank 1-3, small shapes and strides) go through coalesce,
composition, complement, right_inverse, logical_divide, zipped_divide and
logical_product in both implementations.  A case counts as 'same' if shape
and stride are identical, 'equal' if the functions agree on every
coordinate of the domain."""

import random
import sys

sys.path.insert(0, sys.argv[1] if len(sys.argv) > 1 else ".")
import pycute as pc                      # noqa: E402
import bw04_cute_layout as my            # noqa: E402


def to_pc(L):
    return pc.Layout(L.shape, L.stride)


def same(a, b):
    return a.shape == b.shape and a.stride == b.stride


def func_equal(a, b):
    n = pc.size(b.shape)
    return my.size(a) == n and all(a(i) == b(i) for i in range(n))


def rnd_layout(rng, maxrank=3):
    r = rng.randint(1, maxrank)
    shp = tuple(rng.choice([1, 2, 3, 4, 8]) for _ in range(r))
    std = tuple(rng.choice([0, 1, 2, 4, 8, 16, 32]) for _ in range(r))
    return my.Layout(shp if r > 1 else shp[0], std if r > 1 else std[0])


def compact_layout(rng):
    """A random injective, complementable layout (a permuted column-major)."""
    r = rng.randint(1, 3)
    shp = [rng.choice([2, 3, 4, 8]) for _ in range(r)]
    order = list(range(r)); rng.shuffle(order)
    std = [0] * r; acc = 1
    for k in order:
        std[k] = acc; acc *= shp[k]
    if r == 1:
        return my.Layout(shp[0], std[0])
    return my.Layout(tuple(shp), tuple(std))


rng = random.Random(2026)
stats = {}


def record(op, a, b):
    s = stats.setdefault(op, [0, 0, 0, 0])   # cases, same, equal, differ
    s[0] += 1
    if same(a, b):
        s[1] += 1
    elif func_equal(a, b):
        s[2] += 1
    else:
        s[3] += 1
        if s[3] <= 3:
            print(f"  differ {op}: mine {a}  pycute {b}")


for _ in range(3000):
    A = rnd_layout(rng)
    record("coalesce", my.coalesce(A), pc.coalesce(to_pc(A)))
    B = my.Layout(rng.choice([1, 2, 3, 4, 8]), rng.choice([0, 1, 2, 4]))
    try:
        Rm = my.composition(A, B)
    except my.CompositionError:
        Rm = None
    try:
        Rp = pc.composition(to_pc(A), to_pc(B))
    except (AssertionError, ZeroDivisionError):
        Rp = None
    if Rm is not None and Rp is not None:
        record("composition", Rm, Rp)
    else:
        stats.setdefault("composition rejected (mine/pycute)", [0, 0])
        st = stats["composition rejected (mine/pycute)"]
        st[0] += Rm is None
        st[1] += Rp is None
    C = compact_layout(rng)
    N = C.size() * rng.choice([1, 2, 4])
    record("complement", my.complement(C, N), pc.complement(to_pc(C), N))
    record("right_inverse", my.right_inverse(C), pc.right_inverse(to_pc(C)))
    D = compact_layout(rng)
    T = my.Layout(rng.choice([2, 4]), rng.choice([1, 2]))
    if D.size() % (T.size() * T.stride) == 0:
        try:
            Rm = my.logical_divide(D, T)
        except my.CompositionError:
            Rm = None
        try:
            Rp = pc.logical_divide(to_pc(D), to_pc(T))
        except AssertionError:
            Rp = None
        if Rm is not None and Rp is not None:
            record("logical_divide", Rm, Rp)
        else:
            st = stats.setdefault("logical_divide rejected (mine/pycute)", [0, 0])
            st[0] += Rm is None
            st[1] += Rp is None
    record("logical_product", my.logical_product(C, D), pc.logical_product(to_pc(C), to_pc(D)))
    if C.rank() == 2 and D.rank() == 2:
        t = (rng.choice([1, 2]), rng.choice([1, 2]))
        if C[0].size() % t[0] == 0 and C[1].size() % t[1] == 0:
            try:
                record("zipped_divide", my.zipped_divide(C, t), pc.zipped_divide(to_pc(C), t))
            except (my.CompositionError, AssertionError):
                stats.setdefault("zipped_divide rejected", [0, 0])[0] += 1

print(f"{'operation':<36}{'cases':>7}{'same':>7}{'equal':>7}{'differ':>7}")
for op, s in stats.items():
    if len(s) == 4:
        print(f"{op:<36}{s[0]:>7}{s[1]:>7}{s[2]:>7}{s[3]:>7}")
    else:
        print(f"{op:<36}  mine {s[0]}, pycute {s[1]}")

# the paper's examples through pycute directly
print("pycute on selected worked examples:")
for name, A, B in [("(4,6,8,10):(2,3,5,7) o 6:12", ((4, 6, 8, 10), (2, 3, 5, 7)), (6, 12)),
                   ("(8,64):(64,1) o ((4,4),4):((16,1),4)", ((8, 64), (64, 1)), (((4, 4), 4), ((16, 1), 4))),
                   ("(16,16):(16,1) o (8,8):(8,1)", ((16, 16), (16, 1)), ((8, 8), (8, 1))),
                   ("(8,8):(8,1) o ((4,8),2):((16,1),8)", ((8, 8), (8, 1)), (((4, 8), 2), ((16, 1), 8)))]:
    print(f"  {name} = {pc.composition(pc.Layout(*A), pc.Layout(*B))}"
          f"   mine {my.composition(my.Layout(*A), my.Layout(*B))}")
print("  logical_divide((8,16):(20,1), <4, 8:2>) =",
      pc.logical_divide(pc.Layout((8, 16), (20, 1)), (4, pc.Layout(8, 2))))
print("  zipped_divide((8,16):(20,1), <4, 8:2>)  =",
      pc.zipped_divide(pc.Layout((8, 16), (20, 1)), (4, pc.Layout(8, 2))))
print("  logical_product((3,4):(4,1), (2,5):(1,2)) =",
      pc.logical_product(pc.Layout((3, 4), (4, 1)), pc.Layout((2, 5), (1, 2))))
print("  complement(((2,2),(2,2)):((8,2),(64,256)), 4096) =",
      pc.complement(pc.Layout(((2, 2), (2, 2)), ((8, 2), (64, 256))), 4096))
print("  right_inverse((4,8):(8,1)) =", pc.right_inverse(pc.Layout((4, 8), (8, 1))))
print("  (4,2,8):(3,12,97) o 3:3 : ", end="")
try:
    print(pc.composition(pc.Layout((4, 2, 8), (3, 12, 97)), pc.Layout(3, 3)))
except AssertionError:
    print("pycute rejects it (assertion); mine gives",
          my.composition(my.Layout((4, 2, 8), (3, 12, 97)), my.Layout(3, 3)))

# compositions that only pycute accepts: are its results right?
rng = random.Random(99)
acc = wrong = 0
for _ in range(20000):
    A = rnd_layout(rng)
    B = my.Layout(rng.choice([1, 2, 3, 4, 8]), rng.choice([0, 1, 2, 4]))
    try:
        my.composition(A, B)
        continue
    except my.CompositionError:
        pass
    try:
        Rp = pc.composition(to_pc(A), to_pc(B))
    except AssertionError:
        continue
    acc += 1
    n = pc.size(Rp.shape)
    if n != B.size() or any(Rp(i) != A(B(i)) for i in range(n)):
        wrong += 1
print(f"compositions rejected by mine but returned by pycute: {acc}, of which wrong "
      f"(size or values differ from A(B(i))): {wrong}")
