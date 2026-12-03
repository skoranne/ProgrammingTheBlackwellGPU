# gold.jl : correlation spectrum of a Gold family in Julia.
#
# The whole computation is one `mapreduce` over the pair indices 0:K^2-1.
# `GoldPair` holds the packed sequences in an array of whatever kind it is
# given: a Vector runs on the CPU threads, a CuArray runs on the GPU, and the
# function that does the work (`(g::GoldPair)(p)`) is the same Julia code in
# both cases, compiled by Julia's JIT once for the host and once (by
# GPUCompiler/LLVM) for the GPU.
#
#   julia -t 20 gold.jl [n=10] [reps=3] [cpu|gpu|both]
using Printf

struct GoldPair{A}
    D::A          # (W2, K) packed, doubled sequences
    N::Int; K::Int; W::Int; t::Int
    lastmask::UInt64
end

@inline window(D, j, k, w) = begin
    q = (k >> 6) + w + 1; r = k & 63          # 1-based word index
    r == 0 ? D[q, j] : (D[q, j] >> r) | (D[q + 1, j] << (64 - r))
end

# five counters of one ordered pair: C = -1, -t, t-2, N (peak), other
@inline function (g::GoldPair)(p)
    i = div(p, g.K) + 1; j = p % g.K + 1
    c0 = c1 = c2 = c3 = c4 = 0
    for k in 0:g.N-1
        ones = 0
        for w in 0:g.W-1
            x = xor(g.D[w + 1, i], window(g.D, j, k, w))
            ones += count_ones(w == g.W - 1 ? x & g.lastmask : x)
        end
        c = g.N - 2ones
        if c == -1;           c0 += 1
        elseif c == -g.t;     c1 += 1
        elseif c == g.t - 2;  c2 += 1
        elseif c == g.N;      c3 += 1
        else                  c4 += 1
        end
    end
    return (c0, c1, c2, c3, c4)
end

combine(a, b) = a .+ b

# ------------------------------------------------------------- host side
const SETUP = Dict(5 => ([3, 5], 3), 6 => ([5, 6], 5), 7 => ([6, 7], 3),
                   9 => ([5, 9], 3), 10 => ([3, 10], 65), 11 => ([9, 11], 3))

function mseq(n, taps)
    r = ones(Int, n); s = zeros(Int, 2^n - 1)
    for i in eachindex(s)
        s[i] = r[n]
        fb = 0
        for t in taps; fb = xor(fb, r[t]); end
        r[2:n] = r[1:n-1]; r[1] = fb
    end
    s
end

function family(n)
    taps, q = SETUP[n]
    N = 2^n - 1; K = 2^n + 1; W = cld(N, 64); W2 = cld(2N, 64) + 1
    t = 1 + 2^((n + (isodd(n) ? 1 : 2)) >> 1)
    tail = N - 64(W - 1)
    lastmask = tail == 64 ? typemax(UInt64) : (UInt64(1) << tail) - 1
    u = mseq(n, taps); v = [u[mod(q * i, N) + 1] for i in 0:N-1]
    D = zeros(UInt64, W2, K)
    for c in 0:K-1, i in 0:2N-1
        tt = i % N
        bit = c == 0 ? u[tt + 1] : c == 1 ? v[tt + 1] : xor(u[tt + 1], v[(tt + c - 2) % N + 1])
        bit == 1 && (D[i >> 6 + 1, c + 1] |= UInt64(1) << (i & 63))
    end
    D, N, K, W, t, lastmask
end

function gps_check()   # IS-GPS-200 first 10 chips (octal) of C/A PRN 1..10
    sel = [(2, 6), (3, 7), (4, 8), (5, 9), (1, 9), (2, 10), (1, 8), (2, 9), (3, 10), (2, 3)]
    expect = [0o1440, 0o1620, 0o1710, 0o1744, 0o1133, 0o1455, 0o1131, 0o1454, 0o1626, 0o1504]
    bad = 0
    for p in 1:10
        g1 = ones(Int, 10); g2 = ones(Int, 10); first = 0
        for _ in 1:10
            first = 2first + xor(g1[10], g2[sel[p][1]], g2[sel[p][2]])
            f1 = xor(g1[3], g1[10]); f2 = xor(g2[2], g2[3], g2[6], g2[8], g2[9], g2[10])
            g1[2:10] = g1[1:9]; g1[1] = f1; g2[2:10] = g2[1:9]; g2[1] = f2
        end
        bad += first != expect[p]
    end
    bad
end

# mapreduce over the CPU threads: the same call, split into one chunk per thread
function tmapreduce(f, op, r; init)
    chunks = Iterators.partition(r, cld(length(r), 8Threads.nthreads()))
    tasks = [Threads.@spawn mapreduce(f, op, c; init) for c in chunks]
    mapreduce(fetch, op, tasks; init)
end

function report(variant, n, best, g, S)
    ok = S[5] == 0 && S[4] == g.K
    @printf(stderr, "gold julia %s n=%d: %d %d %d %d %d -> %s; GPS C/A PRN1-10 %s\n", variant, n, S...,
            ok ? "three-valued" : "NOT three-valued", gps_check() == 0 ? "ok" : "MISMATCH")
    @printf("RESULT kernel=gold variant=%s lang=julia threads=%d n=%d seconds=%.6f work=%.6e unit=correlations m1=%d mt=%d tm2=%d peak=%d other=%d\n",
            variant, variant == "cpu" ? Threads.nthreads() : 0, n, best, g.K^2 * g.N, S...)
end

function main(args)
    n = length(args) >= 1 ? parse(Int, args[1]) : 10
    reps = length(args) >= 2 ? parse(Int, args[2]) : 3
    where_ = length(args) >= 3 ? args[3] : "both"
    D, N, K, W, t, lastmask = family(n)
    pairs = 0:K^2-1
    zero5 = (0, 0, 0, 0, 0)
    if where_ in ("cpu", "both")
        g = GoldPair(D, N, K, W, t, lastmask)
        S = tmapreduce(g, combine, pairs; init=zero5)          # compile
        best = minimum(@elapsed(S = tmapreduce(g, combine, pairs; init=zero5)) for _ in 1:reps)
        report("cpu", n, best, g, S)
    end
    if where_ in ("gpu", "both")
        @eval using CUDA
        Base.invokelatest(gpu_run, D, N, K, W, t, lastmask, n, reps, zero5)
    end
end

function gpu_run(D, N, K, W, t, lastmask, n, reps, zero5)
    Dd = CUDA.CuArray(D)                     # the sequences, copied to the device once
    # A kernel argument must be a plain bits value. `cudaconvert` turns the
    # CuArray into the CuDeviceArray that kernels see, so g is such a value.
    g = GoldPair(CUDA.cudaconvert(Dd), N, K, W, t, lastmask)
    p = CUDA.CuArray(collect(0:K^2-1))
    # the GPU version differs from the CPU version only in the array types
    S = mapreduce(g, combine, p; init=zero5)                  # compile
    best = minimum(@elapsed(begin
        S = mapreduce(g, combine, p; init=zero5)
    end) for _ in 1:reps)
    GC.@preserve Dd report("gpu", n, best, g, S)
end

main(ARGS)
