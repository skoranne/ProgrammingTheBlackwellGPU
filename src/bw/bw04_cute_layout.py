"""bw04_cute_layout.py : a small, self-contained implementation of the CuTe
layout algebra for the chapter "CuTe: Layouts as an Algebra".

Written from the definitions in C. Cecka, "CuTe Layout Representation and
Algebra" (arXiv 2603.02298) and checked against CUTLASS's pycute and CuTe C++
(see bw04_check_pycute.py and bw04_print_layout.cu).  Pure Python 3, no
dependencies.

    shapes, strides, coordinates : int or (nested) tuple of int
    Layout(shape, stride)        : the function  coordinate -> offset

Operations: size, cosize, rank, depth, idx2crd, crd2idx, coalesce,
composition, complement, right_inverse, left_inverse, logical_divide,
zipped_divide, tiled_divide, logical_product, blocked_product, raked_product,
Swizzle.  Helpers print a layout as a grid (text, or a TikZ value list).
"""

from functools import reduce


# ---------------------------------------------------------------- int tuples
def is_int(x):
    return isinstance(x, int)


def flatten(t):
    if is_int(t):
        return (t,)
    return tuple(e for x in t for e in flatten(x))


def product(t):
    return t if is_int(t) else reduce(lambda a, b: a * b, (product(x) for x in t), 1)


def rank_of(t):
    return 1 if is_int(t) else len(t)


def depth_of(t):
    return 0 if is_int(t) else 1 + max((depth_of(x) for x in t), default=0)


def ceil_div(a, b):
    return -(-a // b)


def idx2crd(i, shape):
    """Integral index -> natural coordinate of `shape`, colexicographic
    (leftmost mode fastest).  Works for i >= size: the last mode absorbs it."""
    if is_int(shape):
        return i
    out, rest = [], i
    for k, s in enumerate(shape):
        if k == len(shape) - 1:
            out.append(idx2crd(rest, s))
        else:
            n = product(s)
            out.append(idx2crd(rest % n, s))
            rest //= n
    return tuple(out)


def crd2idx(crd, shape, stride):
    """Inner product of a coordinate with the stride.  The coordinate may be
    an integer (any mode), or a tuple that is weakly congruent to `shape`."""
    if is_int(crd):
        crd = idx2crd(crd, shape)
    if is_int(shape):
        assert is_int(crd)
        return crd * stride
    return sum(crd2idx(c, s, d) for c, s, d in zip(crd, shape, stride))


# ---------------------------------------------------------------- layout
class Layout:
    def __init__(self, shape, stride=None):
        if stride is None:                 # default: column-major (compact)
            stride = prefix_product(shape)
        self.shape, self.stride = shape, stride
        assert rank_of(shape) == rank_of(stride) or is_int(shape) == is_int(stride)

    # the layout function
    def __call__(self, *crd):
        if len(crd) == 1:
            crd = crd[0]
        return crd2idx(crd, self.shape, self.stride)

    def __getitem__(self, i):            # sub-layout (mode i)
        if is_int(self.shape):
            assert i == 0
            return self
        return Layout(self.shape[i], self.stride[i])

    def __len__(self):
        return rank_of(self.shape)

    def __eq__(self, other):
        return self.shape == other.shape and self.stride == other.stride

    def __repr__(self):
        return f"{fmt(self.shape)}:{fmt(self.stride)}"

    def size(self):
        return product(self.shape)

    def cosize(self):                     # one past the largest offset
        return self(self.size() - 1) + 1

    def rank(self):
        return rank_of(self.shape)

    def depth(self):
        return depth_of(self.shape)

    def image(self):
        return [self(i) for i in range(self.size())]


def fmt(t):
    return str(t) if is_int(t) else "(" + ",".join(fmt(x) for x in t) + ")"


def prefix_product(shape, init=1):
    """Exclusive prefix product with the profile of `shape`."""
    if is_int(shape):
        return init
    out = []
    for s in shape:
        out.append(prefix_product(s, init))
        init *= product(s)
    return tuple(out)


def make_layout(*layouts):
    """Concatenation: (L0, L1, ...) as one layout with one mode per argument."""
    if len(layouts) == 1 and not isinstance(layouts[0], Layout):
        layouts = tuple(layouts[0])
    return Layout(tuple(L.shape for L in layouts), tuple(L.stride for L in layouts))


def size(L):
    return L if is_int(L) else L.size()


def cosize(L):
    return L.cosize()


def _from_modes(modes):
    """Build a flat layout from a list of (shape, stride) pairs."""
    if not modes:
        return Layout(1, 0)
    if len(modes) == 1:
        return Layout(*modes[0])
    return Layout(tuple(s for s, _ in modes), tuple(d for _, d in modes))


# ---------------------------------------------------------------- coalesce
def coalesce(L, profile=None):
    """Shortest flat layout with the same values on the integers 0..size-1.
    With a tuple `profile`, coalesce each mode separately (by-mode)."""
    if profile is not None and not is_int(profile):
        return make_layout([coalesce(L[i], profile[i]) for i in range(len(profile))]
                           + [L[i] for i in range(len(profile), len(L))])
    modes = []
    for s, d in zip(flatten(L.shape), flatten(L.stride)):
        if s == 1:
            continue                      # a size-1 mode never contributes
        if modes and modes[-1][0] * modes[-1][1] == d:
            modes[-1] = (modes[-1][0] * s, modes[-1][1])   # contiguous: merge
        else:
            modes.append((s, d))
    return _from_modes(modes)


# ---------------------------------------------------------------- composition
class CompositionError(ValueError):
    pass


def _compose_base(A, s, d):
    """A o (s:d) for integers s, d.  Divide the first d elements out of A,
    then keep the first s elements of what is left (Cecka, Sec. 3.3.2)."""
    if d == 0:
        return Layout(s, 0)
    A = coalesce(A)
    shapes, strides = flatten(A.shape), flatten(A.stride)
    out, rest_s, rest_d = [], s, d
    for r in range(len(shapes) - 1):
        S, D = shapes[r], strides[r]
        if rest_s == 1:
            break
        if (rest_s - 1) * rest_d < S:     # the remaining range fits in mode r
            out.append((rest_s, rest_d * D))
            rest_s = 1
            break
        if S % rest_d and rest_d % S:
            raise CompositionError(f"stride divisibility: {S} and {rest_d}")
        q = max(1, S // rest_d)           # this mode after dividing out
        n = min(q, rest_s)                # ... and keeping rest_s elements
        if rest_s % n:
            raise CompositionError(f"shape divisibility: {n} does not divide {rest_s}")
        if n > 1:
            out.append((n, rest_d * D))
        rest_s //= n
        rest_d = ceil_div(rest_d, S)
    if rest_s != 1 or not out:
        out.append((rest_s, rest_d * strides[-1]))
    return _from_modes(out)


def composition(A, B):
    """R = A o B : R(c) = A(B(c)) for every coordinate c of B; R has B's shape
    (refined).  B may be a Layout, an int (= int:1) or a tuple tiler <B0,B1,...>
    that is applied mode by mode."""
    if B is None:
        return A
    if is_int(B):
        return _compose_base(A, B, 1)
    if not isinstance(B, Layout):         # tiler: by-mode composition
        return make_layout([composition(A[i], B[i]) for i in range(len(B))]
                           + [A[i] for i in range(len(B), len(A))])
    if is_int(B.shape):
        return _compose_base(A, B.shape, B.stride)
    return make_layout([composition(A, B[i]) for i in range(len(B))])


# ---------------------------------------------------------------- complement
def complement(L, N=1):
    """The layout of the offsets in [0, N) that L does not reach, ordered and
    disjoint from L's image (Cecka, Sec. 3.5)."""
    modes = sorted((d, s) for s, d in zip(flatten(L.shape), flatten(L.stride))
                   if d != 0 and s != 1)
    out, cur = [], 1
    for d, s in modes:
        assert cur <= d, "overlapping modes: no complement"
        out.append((d // cur, cur))
        cur = s * d
    out.append((ceil_div(N, cur), cur))
    R = coalesce(_from_modes(out))
    # a trivial complement keeps its stride (Cecka writes 1:32, not 1:0)
    return Layout(1, cur) if R.size() == 1 else R


def complement_uncoalesced(L, N=1):
    """As complement, but keep the modes (useful to show the 'holes')."""
    modes = sorted((d, s) for s, d in zip(flatten(L.shape), flatten(L.stride))
                   if d != 0 and s != 1)
    out, cur = [], 1
    for d, s in modes:
        out.append((d // cur, cur))
        cur = s * d
    out.append((ceil_div(N, cur), cur))
    return _from_modes(out)


# ---------------------------------------------------------------- inverses
def right_inverse(L):
    """Largest R with L(R(k)) = k for k < size(R): follows the contiguous
    run of offsets 0, 1, 2, ... through the modes of L."""
    shapes, strides = flatten(L.shape), flatten(L.stride)
    pre = flatten(prefix_product(shapes))
    out, cur = [], 1
    for d, s, p in sorted(zip(strides, shapes, pre)):
        if s == 1:
            continue
        if d != cur:
            break
        out.append((s, p))
        cur = s * d
    return coalesce(_from_modes(out))


def left_inverse(L):
    """For an injective layout whose sorted strides divide each other: a
    layout P with P(L(c)) = c (as integral coordinate) for every c.  Offsets
    that L does not reach map somewhere (the paper's pseudo-inverse)."""
    shapes, strides = flatten(L.shape), flatten(L.stride)
    pre = flatten(prefix_product(shapes))
    m = sorted((d, s, p) for s, d, p in zip(shapes, strides, pre) if s != 1)
    out, cur = [], 1
    for k, (d, s, p) in enumerate(m):
        assert d % cur == 0 and d >= cur, "not a tractable injective layout"
        if d > cur:
            out.append((d // cur, 0))     # offsets between the modes: unused
        span = (m[k + 1][0] // d) if k + 1 < len(m) else s
        assert span >= s, "overlapping modes"
        out.append((span, p))
        cur = d * span
    return coalesce(_from_modes(out))


# ---------------------------------------------------------------- divide
def logical_divide(A, B):
    """A / B = A o (B, B*) with B* the complement of B in size(A): mode 0 is
    the tile B picks out, mode 1 iterates over the tiles."""
    if B is None:
        return A
    if is_int(B):
        B = Layout(B, 1)
    if not isinstance(B, Layout):         # tiler: by mode
        return make_layout([logical_divide(A[i], B[i]) for i in range(len(B))]
                           + [A[i] for i in range(len(B), len(A))])
    return composition(A, make_layout(B, complement(B, size(A))))


def zipped_divide(A, tiler):
    """((tile modes...), (rest modes...)) : tile first, grid of tiles second."""
    if isinstance(tiler, Layout) or is_int(tiler):
        return logical_divide(A, tiler)
    parts = [logical_divide(A[i], tiler[i]) for i in range(len(tiler))]
    rest = [A[i] for i in range(len(tiler), len(A))]
    return make_layout(make_layout([p[0] for p in parts]),
                       make_layout([p[1] for p in parts] + rest))


def tiled_divide(A, tiler):
    """((tile modes...), rest0, rest1, ...)"""
    z = zipped_divide(A, tiler)
    return make_layout([z[0]] + [z[1][i] for i in range(len(z[1]))])


# ---------------------------------------------------------------- product
def logical_product(A, B):
    """A x B = (A, A* o B) with A* the complement of A in size(A)*cosize(B):
    every element of B replaced by a shifted copy of A."""
    return make_layout(A, composition(complement(A, size(A) * cosize(B)), B))


def blocked_product(A, B):
    """Rank-2 A (tile) and B (grid): ((A0,B0),(A1,B1)), each tile contiguous."""
    R = logical_product(A, B)
    return make_layout(make_layout(R[0][0], R[1][0]), make_layout(R[0][1], R[1][1]))


def raked_product(A, B):
    """Rank-2 A and B: ((B0,A0),(B1,A1)), the tile is spread over the grid."""
    R = logical_product(A, B)
    return make_layout(make_layout(R[1][0], R[0][0]), make_layout(R[1][1], R[0][1]))


# ---------------------------------------------------------------- swizzle
class Swizzle:
    """CuTe Swizzle<B,M,S>: XOR the B bits at position M+S into the B bits at
    position M.  offset -> offset ^ ((offset & yyy) >> S)."""

    def __init__(self, B, M, S):
        self.B, self.M, self.S = B, M, S
        self.yyy = ((1 << B) - 1) << (M + S)

    def __call__(self, x):
        return x ^ ((x & self.yyy) >> self.S)

    def __repr__(self):
        return f"Sw<{self.B},{self.M},{self.S}>"


class ComposedLayout:
    """f o L : a function (e.g. a swizzle) applied after a layout."""

    def __init__(self, f, L):
        self.f, self.L = f, L

    def __call__(self, *c):
        return self.f(self.L(*c))

    def size(self):
        return self.L.size()

    def __repr__(self):
        return f"{self.f} o {self.L}"


# ---------------------------------------------------------------- printing
def grid(L, rows=None, cols=None):
    """Values of a rank-2 layout as a list of rows: entry [m][n] = L(m, n)."""
    if rows is None:
        rows = product(L.shape[0]) if not isinstance(L, ComposedLayout) else product(L.L.shape[0])
        cols = product(L.shape[1]) if not isinstance(L, ComposedLayout) else product(L.L.shape[1])
    return [[L((m, n)) for n in range(cols)] for m in range(rows)]


def print_grid(L, rows=None, cols=None, title=None):
    g = grid(L, rows, cols)
    w = max(len(str(v)) for r in g for v in r)
    print(title if title else repr(L))
    for r in g:
        print("  " + " ".join(str(v).rjust(w) for v in r))


def tikz_list(L, rows=None, cols=None):
    """Values in row-major order, comma separated, for a TikZ \\foreach."""
    return ",".join(str(v) for r in grid(L, rows, cols) for v in r)


# ---------------------------------------------------------------- checks
def check_composition(A, B, R):
    return all(R(i) == A(B(i)) for i in range(size(B))) and size(R) == size(B)


def check_complement(L, C, N):
    img = set(L.image())
    ok = all(C(a) not in img for a in range(1, C.size()))
    ok &= all(C(a - 1) < C(a) for a in range(1, C.size()))
    return ok and size(L) * C.size() >= N


def is_bijection(L):
    return sorted(L.image()) == list(range(L.size()))
