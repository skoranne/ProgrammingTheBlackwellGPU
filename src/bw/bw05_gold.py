# bw05_gold.py : the Gold correlation spectrum of src/gold (gold.h, gold_opt.cu)
# in cuTile.  cuda.tile 1.2 has bitwise and/or/xor/shift on integer tiles but
# no population count, so popcount is written with the SWAR (SIMD within a
# register) identity on uint64 tiles.
#
# One tile block takes a tile of TA sequences a (rows of D) and one sequence b.
# The TA x W words of the a's are loaded once.  For every shift k the W words of
# the window of b starting at bit k are gathered (two neighbouring words, shifted
# and or-ed); the XOR with all TA rows, the popcount, the row sum and the
# classification into the five counters are tile operations.  The block adds its
# five counts to the global counters with atomics.
#
# Family generation is a NumPy port of gold_family() in src/gold/gold.h; the
# known counts for n = 9, 10, 11 are those of book/data/raw/gold/gb10.txt.
# Usage: python bw05_gold.py [n = 10] [TA list = 32,64,128]
import sys
import time

import cuda.tile as ct
import numpy as np
import torch

from bw05_common import header, report

ConstInt = ct.Constant[int]
KNOWN = {9: (67370494, 31457040, 35651312, 513, 0),
         10: (806353406, 125828880, 142606064, 1025, 0),
         11: (4299159550, 2080373792, 2214591456, 2049, 0)}
SETUP = {5: ([3, 5], 3), 6: ([5, 6], 5), 7: ([6, 7], 3), 9: ([5, 9], 3), 10: ([3, 10], 65), 11: ([9, 11], 3)}


def gold_family(n):
    taps, q = SETUP[n]
    N, K = (1 << n) - 1, (1 << n) + 1
    W = (N + 63) // 64
    W2 = (2 * N + 63) // 64 + 1
    t = 1 + (1 << ((n + (1 if n % 2 else 2)) // 2))
    tail = N - 64 * (W - 1)
    lastmask = (1 << 64) - 1 if tail == 64 else (1 << tail) - 1
    r = [1] * n
    u = np.zeros(N, dtype=np.uint8)
    for i in range(N):
        u[i] = r[n - 1]
        fb = 0
        for tp in taps:
            fb ^= r[tp - 1]
        r = [fb] + r[:-1]
    v = u[(q * np.arange(N)) % N]
    D = np.zeros((K, W2), dtype=np.uint64)
    idx = np.arange(2 * N)
    tt = idx % N
    for c in range(K):
        bits = u[tt] if c == 0 else v[tt] if c == 1 else u[tt] ^ v[(tt + c - 2) % N]
        for i in np.nonzero(bits)[0]:
            D[c, i >> 6] |= np.uint64(1) << np.uint64(i & 63)
    return D, dict(n=n, N=N, K=K, W=W, W2=W2, t=t, lastmask=lastmask)


M1 = 0x5555555555555555
M2 = 0x3333333333333333
M4 = 0x0F0F0F0F0F0F0F0F
H01 = 0x0101010101010101


@ct.function
def popcount64(x):
    """SWAR population count of every uint64 element of a tile."""
    x = x - ((x >> 1) & M1)
    x = (x & M2) + ((x >> 2) & M2)
    x = (x + (x >> 4)) & M4
    return (x * H01) >> 56


@ct.kernel
def gold_kernel(D, tot, N: ConstInt, K: ConstInt, T: ConstInt, LASTMASK: ConstInt,
                TA: ConstInt, W: ConstInt):
    ia = ct.bid(0)          # tile of TA sequences a
    j = ct.bid(1)           # sequence b
    a = ct.load(D, index=(ia, 0), shape=(TA, W), padding_mode=ct.PaddingMode.ZERO)
    col = ct.reshape(ct.arange(W, dtype=ct.int32), (1, W))
    full = ct.full((1, W), 0xFFFFFFFFFFFFFFFF, dtype=ct.uint64)
    last = ct.full((1, W), LASTMASK, dtype=ct.uint64)
    mask = ct.where(col == W - 1, last, full)
    a = a & mask
    row = ia * TA + ct.arange(TA, dtype=ct.int32)
    valid = row < K
    c0 = ct.full((TA,), 0, dtype=ct.int32)
    c1 = ct.full((TA,), 0, dtype=ct.int32)
    c2 = ct.full((TA,), 0, dtype=ct.int32)
    c3 = ct.full((TA,), 0, dtype=ct.int32)
    c4 = ct.full((TA,), 0, dtype=ct.int32)
    one = ct.full((TA,), 1, dtype=ct.int32)
    zero = ct.full((TA,), 0, dtype=ct.int32)
    for k in range(N):
        q = k >> 6
        r = ct.full((1, W), k & 63, dtype=ct.uint64)
        lo = ct.gather(D, (j, col + q))
        hi = ct.gather(D, (j, col + (q + 1)))
        # window word = (lo >> r) | (hi << (64 - r)), written without a shift by 64
        win = (lo >> r) | ((hi << 1) << (63 - r))
        ones = ct.sum(popcount64((a ^ win) & mask), axis=1)
        c = N - 2 * ct.astype(ones, ct.int32)
        is0 = c == -1
        is1 = c == -T
        is2 = c == T - 2
        is3 = c == N
        is4 = ~(is0 | is1 | is2 | is3)
        c0 += ct.where(is0 & valid, one, zero)
        c1 += ct.where(is1 & valid, one, zero)
        c2 += ct.where(is2 & valid, one, zero)
        c3 += ct.where(is3 & valid, one, zero)
        c4 += ct.where(is4 & valid, one, zero)
    ct.atomic_add(tot, 0, ct.astype(ct.sum(c0), ct.uint64))
    ct.atomic_add(tot, 1, ct.astype(ct.sum(c1), ct.uint64))
    ct.atomic_add(tot, 2, ct.astype(ct.sum(c2), ct.uint64))
    ct.atomic_add(tot, 3, ct.astype(ct.sum(c3), ct.uint64))
    ct.atomic_add(tot, 4, ct.astype(ct.sum(c4), ct.uint64))


@ct.kernel
def gold_kernel3(D, tot, N: ConstInt, K: ConstInt, T: ConstInt, LASTMASK: ConstInt,
                 TA: ConstInt, W: ConstInt, KT: ConstInt):
    """As gold_kernel, but KT shifts at a time: the XOR is a TA x KT x W tile."""
    ia = ct.bid(0)
    j = ct.bid(1)
    a = ct.load(D, index=(ia, 0), shape=(TA, W), padding_mode=ct.PaddingMode.ZERO)
    col = ct.reshape(ct.arange(W, dtype=ct.int32), (1, W))
    mask = ct.where(col == W - 1, ct.full((1, W), LASTMASK, dtype=ct.uint64),
                    ct.full((1, W), 0xFFFFFFFFFFFFFFFF, dtype=ct.uint64))
    a3 = ct.reshape(a & mask, (TA, 1, W))
    mask3 = ct.reshape(mask, (1, 1, W))
    row = ct.reshape(ia * TA + ct.arange(TA, dtype=ct.int32), (TA, 1))
    kk = ct.reshape(ct.arange(KT, dtype=ct.int32), (KT, 1))
    c0 = ct.full((TA, KT), 0, dtype=ct.int32)
    c1 = ct.full((TA, KT), 0, dtype=ct.int32)
    c2 = ct.full((TA, KT), 0, dtype=ct.int32)
    c3 = ct.full((TA, KT), 0, dtype=ct.int32)
    c4 = ct.full((TA, KT), 0, dtype=ct.int32)
    one = ct.full((TA, KT), 1, dtype=ct.int32)
    zero = ct.full((TA, KT), 0, dtype=ct.int32)
    for k0 in range(0, N, KT):
        k = kk + k0                               # (KT, 1) shifts
        q = k >> 6
        r = ct.astype(k & 63, ct.uint64)
        kin = k < N
        lo = ct.gather(D, (j, col + q), mask=kin)          # (KT, W)
        hi = ct.gather(D, (j, col + q + 1), mask=kin)
        win = (lo >> r) | ((hi << 1) << (63 - r))
        x = (a3 ^ ct.reshape(win, (1, KT, W))) & mask3   # (TA, KT, W)
        ones = ct.sum(popcount64(x), axis=2)                # (TA, KT)
        c = N - 2 * ct.astype(ones, ct.int32)
        valid = (row < K) & ct.reshape(kin, (1, KT))
        is0 = c == -1
        is1 = c == -T
        is2 = c == T - 2
        is3 = c == N
        is4 = ~(is0 | is1 | is2 | is3)
        c0 += ct.where(is0 & valid, one, zero)
        c1 += ct.where(is1 & valid, one, zero)
        c2 += ct.where(is2 & valid, one, zero)
        c3 += ct.where(is3 & valid, one, zero)
        c4 += ct.where(is4 & valid, one, zero)
    ct.atomic_add(tot, 0, ct.astype(ct.sum(c0), ct.uint64))
    ct.atomic_add(tot, 1, ct.astype(ct.sum(c1), ct.uint64))
    ct.atomic_add(tot, 2, ct.astype(ct.sum(c2), ct.uint64))
    ct.atomic_add(tot, 3, ct.astype(ct.sum(c3), ct.uint64))
    ct.atomic_add(tot, 4, ct.astype(ct.sum(c4), ct.uint64))


def run3(D, tot, P, TA, KT, reps, n):
    stream = torch.cuda.current_stream()
    grid = ((P["K"] + TA - 1) // TA, P["K"], 1)
    args = (D, tot, P["N"], P["K"], P["t"], P["lastmask"], TA, P["W"], KT)
    best = 1e300
    for r in range(reps + 1):
        t0 = time.perf_counter()
        tot.zero_()
        ct.launch(stream, grid, gold_kernel3, args)
        S = tot.cpu().tolist()
        dt = time.perf_counter() - t0
        if r > 0:
            best = min(best, dt)
    ok = n not in KNOWN or tuple(S) == KNOWN[n]
    report("gold", f"cutile3_TA{TA}_KT{KT}", n, best, float(P["K"]) ** 2 * P["N"], "correlations", ok,
           m1=S[0], mt=S[1], tm2=S[2], peak=S[3], other=S[4])


def main():
    n = int(sys.argv[1]) if len(sys.argv) > 1 else 10
    tas = [int(x) for x in sys.argv[2].split(",")] if len(sys.argv) > 2 else [32, 64, 128]
    reps = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    header(f"gold n={n}")
    Dh, P = gold_family(n)
    D = torch.from_numpy(Dh.view(np.int64)).cuda().view(torch.uint64)
    tot = torch.zeros(5, dtype=torch.uint64, device="cuda")
    stream = torch.cuda.current_stream()
    for TA in tas:
        grid = ((P["K"] + TA - 1) // TA, P["K"], 1)
        args = (D, tot, P["N"], P["K"], P["t"], P["lastmask"], TA, P["W"])
        best = 1e300
        for r in range(reps + 1):        # r = 0: compile + warm-up
            t0 = time.perf_counter()
            tot.zero_()
            ct.launch(stream, grid, gold_kernel, args)
            S = tot.cpu().tolist()       # as gold_opt.cu: memset, kernel, copy back
            dt = time.perf_counter() - t0
            if r > 0:
                best = min(best, dt)
        ok = n not in KNOWN or tuple(S) == KNOWN[n]
        report("gold", f"cutile_TA{TA}", n, best, float(P["K"]) ** 2 * P["N"], "correlations", ok,
               m1=S[0], mt=S[1], tm2=S[2], peak=S[3], other=S[4])
    kts = [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 else [4, 8]
    for TA in tas:
        for KT in kts:
            try:
                run3(D, tot, P, TA, KT, reps, n)
            except Exception as ex:  # noqa: BLE001
                print(f"FAIL gold3 TA{TA} KT{KT}: {type(ex).__name__}: {str(ex)[:400]}")


if __name__ == "__main__":
    main()
