# CUDA backend for GateSim (optional; needs a functional CUDA.jl in the session).
#
#   using JuliaXLS, CUDA
#   include(JuliaXLS.GateSim.cuda_backend_path())
#   sim = JuliaXLS.GateSim.Simulator(c; backend=:cuda, lanes=65536)
#
# The value matrix (W words x nodes), the netlist arrays, the flip-flop scratch, the activity counters,
# the forces and the RAM contents stay on the device. One kernel per logic level evaluates all nodes of
# the level for all lanes; a cycle is a fixed sequence of kernel launches with no host read-back unless
# the design needs the settle loop (latches, set / reset driven by logic), a trace is being recorded,
# or the caller reads values (`peek`, `signature`, `mismatch_lanes`).

module GateSimCuda

using CUDA
import JuliaXLS.GateSim as GS
import JuliaXLS.GateSim: Lit, CompiledNetlist, ForceSet, RamState, Trace

struct CudaRam
    np::Int
    ab::Int
    width::Int
    nm::Int
    mask_bits::Int
    depth::Int
    lits::CuVector{Lit}
    douts::CuVector{Int32}
    mem::CuMatrix{UInt64}
    scratch::CuMatrix{UInt64}
end

mutable struct CudaSim <: GS.AbstractSim
    c::CompiledNetlist
    lanes::Int
    W::Int
    V::CuMatrix{UInt64}
    tmp::CuMatrix{UInt64}
    cycle::Int
    evals::Int
    forces::ForceSet
    activity::Bool
    Vprev::CuMatrix{UInt64}
    toggles::CuVector{UInt64}
    ones::CuVector{UInt64}
    act_cycles::Int
    rams::Vector{CudaRam}
    traces::Vector{Trace}
    # netlist on the device
    fa::CuVector{Lit}
    fb::CuVector{Lit}
    isx::CuVector{UInt8}
    ff_s::CuVector{Int32}
    ff_d::CuVector{Lit}
    ff_en::CuVector{Lit}
    ff_clr::CuVector{Lit}
    ff_pre::CuVector{Lit}
    ff_clr0::CuVector{Lit}
    ff_pre0::CuVector{Lit}
    async_ff::CuVector{Int32}
    la_s::CuVector{Int32}
    la_d::CuVector{Lit}
    la_en::CuVector{Lit}
    la_clr::CuVector{Lit}
    la_pre::CuVector{Lit}
    la_iota::CuVector{Int32}
    flag::CuVector{UInt64}
    # forces on the device
    f_idx::CuVector{Int32}
    f_w::CuVector{Int32}
    f_clr::CuVector{UInt64}
    f_set::CuVector{UInt64}
    threads::Int
end

@inline _gid() = (blockIdx().x - 1) * blockDim().x + threadIdx().x - 1
@inline _v(V, w, l) = @inbounds V[w, (l>>1)%Int+1] ⊻ (zero(UInt64) - (l & 0x00000001) % UInt64)

function k_eval!(V, fa, fb, isx, lo::Int, n::Int, W::Int)
    i = _gid()
    if i < n * W
        node = lo + i ÷ W; w = i % W + 1
        @inbounds begin
            x = _v(V, w, fa[node]); y = _v(V, w, fb[node])
            V[w, node] = isx[node] != 0x00 ? (x ⊻ y) : (x & y)
        end
    end
    return
end

function k_force!(V, idx, fw, clr, set, lo::Int, n::Int)
    i = _gid()
    if i < n
        k = lo + i
        @inbounds begin
            w = Int(fw[k]); j = Int(idx[k])
            V[w, j] = (V[w, j] & ~clr[k]) | set[k]
        end
    end
    return
end

function k_async_pre!(V, ff_s, clr0, pre0, async_ff, n::Int, W::Int)
    i = _gid()
    if i < n * W
        f = Int(@inbounds async_ff[i÷W+1]); w = i % W + 1
        @inbounds begin
            s = Int(ff_s[f])
            V[w, s] = (V[w, s] | _v(V, w, pre0[f])) & ~_v(V, w, clr0[f])
        end
    end
    return
end

function k_async_post!(V, T, ff_s, clr, pre, async_ff, n::Int, W::Int)
    i = _gid()
    if i < n * W
        f = Int(@inbounds async_ff[i÷W+1]); w = i % W + 1
        @inbounds begin
            s = Int(ff_s[f])
            old = V[w, s]
            T[w, f] = old
            V[w, s] = (old | _v(V, w, pre[f])) & ~_v(V, w, clr[f])
        end
    end
    return
end

function k_latch!(V, T, la_s, la_d, la_en, la_clr, la_pre, nff::Int, n::Int, W::Int)
    i = _gid()
    if i < n * W
        f = i ÷ W + 1; w = i % W + 1
        @inbounds begin
            s = Int(la_s[f])
            old = V[w, s]
            T[w, nff+f] = old
            e = _v(V, w, la_en[f])
            new = (e & _v(V, w, la_d[f])) | (~e & old)
            V[w, s] = (new | _v(V, w, la_pre[f])) & ~_v(V, w, la_clr[f])
        end
    end
    return
end

# flag[1] = 1 when a state element differs from its saved value (elements `sel[j]`, saved at column off + sel[j])
function k_changed!(flag, V, T, s_idx, sel, off::Int, n::Int, W::Int)
    i = _gid()
    if i < n * W
        f = Int(@inbounds sel[i÷W+1]); w = i % W + 1
        @inbounds if V[w, Int(s_idx[f])] != T[w, off+f]
            flag[1] = UInt64(1)
        end
    end
    return
end

function k_edge_compute!(T, V, ff_s, ff_d, ff_en, ff_clr, ff_pre, lo::Int, n::Int, W::Int)
    i = _gid()
    if i < n * W
        f = lo + i ÷ W; w = i % W + 1
        @inbounds begin
            en = _v(V, w, ff_en[f])
            x = (en & _v(V, w, ff_d[f])) | (~en & V[w, Int(ff_s[f])])
            T[w, f] = (x | _v(V, w, ff_pre[f])) & ~_v(V, w, ff_clr[f])
        end
    end
    return
end

function k_edge_commit!(V, T, ff_s, lo::Int, n::Int, W::Int)
    i = _gid()
    if i < n * W
        f = lo + i ÷ W; w = i % W + 1
        @inbounds V[w, Int(ff_s[f])] = T[w, f]
    end
    return
end

function k_activity!(V, P, tog, ones, first::Bool, n::Int, W::Int)
    node = _gid() + 1
    if node <= n
        t = UInt64(0); o = UInt64(0)
        @inbounds for w in 1:W
            x = V[w, node]
            t += count_ones(x ⊻ P[w, node]) % UInt64
            o += count_ones(x) % UInt64
            P[w, node] = x
        end
        @inbounds begin
            first || (tog[node] += t)
            ones[node] += o
        end
    end
    return
end

function k_gather!(out, V, lits, n::Int, W::Int)
    i = _gid()
    if i < n * W
        j = i ÷ W + 1; w = i % W + 1
        @inbounds out[w, j] = _v(V, w, lits[j])
    end
    return
end

function k_scatter!(V, idxs, M, n::Int, W::Int)
    i = _gid()
    if i < n * W
        j = i ÷ W + 1; w = i % W + 1
        @inbounds V[w, Int(idxs[j])] = M[w, j]
    end
    return
end

function k_random!(V, idxs, seed::UInt64, t::Int, same::Bool, n::Int, W::Int)
    i = _gid()
    if i < n * W
        j = i ÷ W + 1; w = i % W + 1
        @inbounds begin
            node = idxs[j]
            V[w, Int(node)] = same ? GS._rand_same(seed, node, t) : GS._rand_word(seed, node, w, t)
        end
    end
    return
end

function k_fill!(V, idxs, v::UInt64, n::Int, W::Int)
    i = _gid()
    if i < n * W
        j = i ÷ W + 1; w = i % W + 1
        @inbounds V[w, Int(idxs[j])] = v
    end
    return
end

function k_ram!(V, T, mem, lits, douts, np::Int, ab::Int, width::Int, nm::Int, mask_bits::Int, depth::Int, W::Int)
    w = _gid() + 1
    if w <= W
        GS._ram_word!(V, T, mem, lits, douts, np, ab, width, nm, mask_bits, depth, w)
    end
    return
end

# launch `f(args...)` over `n` work items; the compiled kernel is looked up once per function
const _KERNELS = IdDict{Any,Any}()
function _launch(sim::CudaSim, f::F, n::Int, args...) where {F}
    n <= 0 && return
    t = min(sim.threads, n)
    k = get(_KERNELS, f, nothing)
    if k === nothing
        k = @cuda launch = false f(args...)
        _KERNELS[f] = k
    end
    k(args...; threads=t, blocks=cld(n, t))
    nothing
end

function CudaSim(c::CompiledNetlist; lanes::Int=1024, activity::Bool=false, threads::Int=256, kwargs...)
    CUDA.functional() || error("GateSim: CUDA is not functional in this session")
    W = cld(max(lanes, 1), 64)
    L = 64W
    cu32(x) = CuVector{Lit}(x)
    rams = CudaRam[]
    for r in GS._ram_states(c, 64)                       # host descriptors (the host memory is not used)
        push!(rams, CudaRam(r.np, r.ab, r.width, r.nm, r.mask_bits, r.depth, cu32(r.lits), CuVector{Int32}(r.douts),
                            CUDA.zeros(UInt64, r.depth, L), CUDA.zeros(UInt64, W, r.np * r.width)))
    end
    nact = activity ? c.nnodes : 0
    CudaSim(c, L, W, CUDA.zeros(UInt64, W, c.nnodes), CUDA.zeros(UInt64, W, max(1, length(c.ff_s) + length(c.la_s))), 0, 0, ForceSet(),
            activity, CUDA.zeros(UInt64, activity ? W : 0, nact), CUDA.zeros(UInt64, nact), CUDA.zeros(UInt64, nact), 0,
            rams, Trace[],
            cu32(c.fa), cu32(c.fb), CuVector{UInt8}(UInt8.(c.isxor)),
            CuVector{Int32}(c.ff_s), cu32(c.ff_d), cu32(c.ff_en), cu32(c.ff_clr), cu32(c.ff_pre), cu32(c.ff_clr0), cu32(c.ff_pre0),
            CuVector{Int32}(c.async_ff), CuVector{Int32}(c.la_s), cu32(c.la_d), cu32(c.la_en), cu32(c.la_clr), cu32(c.la_pre),
            CuVector{Int32}(collect(Int32, 1:length(c.la_s))), CUDA.zeros(UInt64, 1), CuVector{Int32}(undef, 0), CuVector{Int32}(undef, 0), CuVector{UInt64}(undef, 0),
            CuVector{UInt64}(undef, 0), threads)
end

function GS._sync_forces!(sim::CudaSim)
    f = sim.forces
    f.dirty || return
    GS._compile_forces!(f, sim.c)
    sim.f_idx = CuVector{Int32}(f.idx); sim.f_w = CuVector{Int32}(f.w)
    sim.f_clr = CuVector{UInt64}(f.clr); sim.f_set = CuVector{UInt64}(f.set)
    nothing
end

function GS._apply_source_forces!(sim::CudaSim, ::Nothing)
    n = sim.forces.nsrc
    n > 0 && _launch(sim, k_force!, n, sim.V, sim.f_idx, sim.f_w, sim.f_clr, sim.f_set, 1, n)
    nothing
end

function GS._eval!(sim::CudaSim, ::Nothing)
    c = sim.c; lp = c.level_ptr; W = sim.W; f = sim.forces
    hasf = !isempty(f.idx)
    for l in 1:length(lp)-1
        n = lp[l+1] - lp[l]
        _launch(sim, k_eval!, n * W, sim.V, sim.fa, sim.fb, sim.isx, lp[l], n, W)
        if hasf
            lo = Int(f.lptr[l]); nf = Int(f.lptr[l+1]) - lo
            nf > 0 && _launch(sim, k_force!, nf, sim.V, sim.f_idx, sim.f_w, sim.f_clr, sim.f_set, lo, nf)
        end
    end
    nothing
end

function GS._async_pre!(sim::CudaSim, ::Nothing)
    n = length(sim.c.async_ff)
    for _ in 1:sim.c.async_passes
        _launch(sim, k_async_pre!, n * sim.W, sim.V, sim.ff_s, sim.ff_clr0, sim.ff_pre0, sim.async_ff, n, sim.W)
    end
    nothing
end

function GS._level_update!(sim::CudaSim, ::Nothing)::Bool
    c = sim.c; W = sim.W
    nff = length(c.ff_s); na = length(c.async_ff); nl = length(c.la_s)
    _launch(sim, k_async_post!, na * W, sim.V, sim.tmp, sim.ff_s, sim.ff_clr, sim.ff_pre, sim.async_ff, na, W)
    _launch(sim, k_latch!, nl * W, sim.V, sim.tmp, sim.la_s, sim.la_d, sim.la_en, sim.la_clr, sim.la_pre, nff, nl, W)
    GS._apply_source_forces!(sim, nothing)
    fill!(sim.flag, 0)
    _launch(sim, k_changed!, na * W, sim.flag, sim.V, sim.tmp, sim.ff_s, sim.async_ff, 0, na, W)
    _launch(sim, k_changed!, nl * W, sim.flag, sim.V, sim.tmp, sim.la_s, sim.la_iota, nff, nl, W)
    Array(sim.flag)[1] != 0                                  # one host read-back per settle pass
end

function GS._edge_compute!(sim::CudaSim, ::Nothing, r::UnitRange{Int})
    n = length(r)
    _launch(sim, k_edge_compute!, n * sim.W, sim.tmp, sim.V, sim.ff_s, sim.ff_d, sim.ff_en, sim.ff_clr, sim.ff_pre, first(r), n, sim.W)
end
function GS._edge_commit!(sim::CudaSim, ::Nothing, r::UnitRange{Int})
    n = length(r)
    _launch(sim, k_edge_commit!, n * sim.W, sim.V, sim.tmp, sim.ff_s, first(r), n, sim.W)
end

function GS._set_clocks!(sim::CudaSim, ::Nothing, high::Bool)
    idxs = CuVector{Int32}(sim.c.clock_idx)
    _launch(sim, k_fill!, length(idxs) * sim.W, sim.V, idxs, high ? typemax(UInt64) : UInt64(0), length(idxs), sim.W)
end

function GS._observe_activity!(sim::CudaSim, ::Nothing)
    n = sim.c.nnodes
    _launch(sim, k_activity!, n, sim.V, sim.Vprev, sim.toggles, sim.ones, sim.act_cycles == 0, n, sim.W)
    nothing
end
GS._activity_arrays(sim::CudaSim) = (Array(sim.toggles), Array(sim.ones))
function GS._reset_activity!(sim::CudaSim)
    fill!(sim.toggles, 0); fill!(sim.ones, 0)
    nothing
end

function GS._ram_edge!(sim::CudaSim, ::Nothing)
    for r in sim.rams
        _launch(sim, k_ram!, sim.W, sim.V, r.scratch, r.mem, r.lits, r.douts, r.np, r.ab, r.width, r.nm, r.mask_bits, r.depth, sim.W)
    end
    nothing
end

function GS._read_lits(sim::CudaSim, lits::AbstractVector{Lit})::Matrix{UInt64}
    n = length(lits)
    n == 0 && return Matrix{UInt64}(undef, sim.W, 0)
    out = CuMatrix{UInt64}(undef, sim.W, n)
    _launch(sim, k_gather!, n * sim.W, out, sim.V, CuVector{Lit}(lits), n, sim.W)
    M = Array(out)
    CUDA.unsafe_free!(out)
    M
end

function GS._write_sources!(sim::CudaSim, idxs::AbstractVector{<:Integer}, M::AbstractMatrix{UInt64})
    n = length(idxs)
    n == 0 && return
    _launch(sim, k_scatter!, n * sim.W, sim.V, CuVector{Int32}(idxs), CuMatrix{UInt64}(M), n, sim.W)
end

const _IDX_CACHE = IdDict{Vector{Int32},CuVector{Int32}}()
function GS._random_sources!(sim::CudaSim, idxs::Vector{Int32}, seed::UInt64, same::Bool=false)
    d = get!(() -> CuVector{Int32}(idxs), _IDX_CACHE, idxs)
    n = length(idxs)
    _launch(sim, k_random!, n * sim.W, sim.V, d, seed, sim.cycle, same, n, sim.W)
end

function GS._reset_state!(sim::CudaSim)
    fill!(sim.V, 0)
    for r in sim.rams; fill!(r.mem, 0); end
    nothing
end

"Wait for the device queue (for timing)."
sync!(sim::CudaSim) = (CUDA.synchronize(); sim)

GS._foreach_ctx(f::F, sim::CudaSim) where {F} = (f(nothing); nothing)

GS.register_backend!(:cuda, CudaSim)

end # module GateSimCuda
