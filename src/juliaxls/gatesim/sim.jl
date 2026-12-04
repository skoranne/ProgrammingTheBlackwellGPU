# Zero-delay, two-state, cycle-based simulation of a CompiledNetlist, bit-parallel over stimulus lanes.
#
# Values are a W x nnodes matrix of UInt64: lane l (1-based) is bit (l-1) & 63 of word (l-1) >> 6 + 1.
# The driver (`step!`, `run!`, `poke!`, ...) is written once against a few backend primitives
# (`_eval!`, `_edge_compute!`, ...); the CPU backend is in this file, the CUDA backend in gpu/cuda_backend.jl.

abstract type AbstractSim end

# ---- forces (fault injection) ----------------------------------------------------------------

"Forced bits, keyed by (node index, word): bits in `clr` are forced, to the value in `set`."
mutable struct ForceSet
    entries::Dict{Tuple{Int32,Int32},Tuple{UInt64,UInt64}}
    dirty::Bool
    idx::Vector{Int32}              # compiled form, sorted by node index (= by level)
    w::Vector{Int32}
    clr::Vector{UInt64}
    set::Vector{UInt64}
    nsrc::Int                       # entries on source nodes come first
    lptr::Vector{Int32}             # per level: first entry
end
ForceSet() = ForceSet(Dict{Tuple{Int32,Int32},Tuple{UInt64,UInt64}}(), false, Int32[], Int32[], UInt64[], UInt64[], 0, Int32[1])
Base.isempty(f::ForceSet) = isempty(f.entries)

function _compile_forces!(f::ForceSet, c::CompiledNetlist)
    ks = sort!(collect(keys(f.entries)))
    n = length(ks)
    f.idx = Int32[k[1] for k in ks]; f.w = Int32[k[2] for k in ks]
    f.clr = UInt64[f.entries[k][1] for k in ks]; f.set = UInt64[f.entries[k][2] for k in ks]
    f.nsrc = searchsortedlast(f.idx, Int32(c.nsrc))
    f.lptr = Int32[searchsortedfirst(f.idx, Int32(p)) for p in c.level_ptr]
    f.dirty = false
    f
end

"""
A place where a value can be forced: a net, or one input pin of a cell (a fan-out branch).
`value ⊻ inv` is what is written to node `idx`.
"""
struct FaultSite
    idx::Int32
    inv::Bool
    name::String
end
Base.show(io::IO, s::FaultSite) = print(io, "FaultSite(", s.name, ")")

"""
    fault_site(c, net) / fault_site(c, instance, pin) -> FaultSite

Site of a net (by any of its bit names) or of a cell pin. Pin sites and sites of nets that share
their node with another net need `compile_netlist(...; faultable=true)`.
"""
function fault_site(c::CompiledNetlist, net::AbstractString)::FaultSite
    id = get(c.netid, String(net), Int32(0))
    id == 0 && error("GateSim: no net '$(net)'")
    (id > 2 && c.net_owner[id]) ||
        error("GateSim: net '$(net)' has no node of its own", c.faultable ? " (constant)" : "; compile with faultable=true")
    l = c.net_lit[id]
    FaultSite(Int32(lit_index(l)), lit_inv(l), String(net))
end
function fault_site(c::CompiledNetlist, inst::AbstractString, pin::AbstractString)::FaultSite
    c.faultable || error("GateSim: pin fault sites need compile_netlist(...; faultable=true)")
    ci = get(c.cell_index, String(inst), Int32(0))
    ci == 0 && error("GateSim: no cell '$(inst)'")
    key = (ci, String(pin))
    nm = string(inst, "/", pin)
    l = get(c.pin_lit, key, typemax(Lit))
    l != typemax(Lit) && return FaultSite(Int32(lit_index(l)), lit_inv(l), nm)
    net = get(c.pin_net, key, Int32(0))
    net == 0 && error("GateSim: cell '$(inst)' has no pin '$(pin)'")
    (net > 2 && c.net_owner[net] && (c.pin_out[key] || c.net_fanout[net] == 1)) ||
        error("GateSim: pin $(nm) is not a fault site (clock pin of a sequential cell, or macro pin)")
    l = c.net_lit[net]
    FaultSite(Int32(lit_index(l)), lit_inv(l), nm)
end

"""
    fault_sites(c; nets=true, pins=true) -> Vector{FaultSite}

All sites of a faultable netlist: one per net with a node of its own, and one per cell input pin
that is a separate fan-out branch (pins on single-fanout nets coincide with the net and are not repeated).
Clock inputs are not sites: flip-flops are clocked by `step!`, not by the value of the clock net.
"""
function fault_sites(c::CompiledNetlist; nets::Bool=true, pins::Bool=true)::Vector{FaultSite}
    out = FaultSite[]
    if nets
        for id in 3:length(c.netnames)
            c.net_owner[id] || continue
            l = c.net_lit[id]
            (lit_index(l) in c.clock_idx) && continue
            push!(out, FaultSite(Int32(lit_index(l)), lit_inv(l), c.netnames[id]))
        end
    end
    if pins
        names = Vector{String}(undef, length(c.cell_index))
        for (k, v) in c.cell_index; names[v] = k; end
        for ((ci, pin), l) in c.pin_lit
            push!(out, FaultSite(Int32(lit_index(l)), lit_inv(l), string(names[ci], "/", pin)))
        end
        sort!(out; by=s -> s.idx)
    end
    out
end

# lanes: :all, a lane number, a collection of lane numbers, or W mask words
function _lane_words(W::Int, lanes)::Vector{UInt64}
    lanes === :all && return fill(typemax(UInt64), W)
    if lanes isa AbstractVector{UInt64}
        length(lanes) == W || error("GateSim: lane mask needs $(W) words")
        return collect(lanes)
    end
    m = zeros(UInt64, W)
    for l in (lanes isa Integer ? (lanes,) : lanes)
        1 <= l <= 64W || error("GateSim: lane $(l) out of range 1:$(64W)")
        m[(l-1)>>6+1] |= UInt64(1) << ((l - 1) & 63)
    end
    m
end

"""
    force!(sim, site, value; lanes=:all)

Hold `site` at `value` (0 / 1) in the given lanes until `release!`. `lanes` is `:all`, a lane number,
a collection of lane numbers, or a vector of `W` mask words. Different lanes can carry different
faults; lanes without a force simulate the good machine.
"""
function force!(sim::AbstractSim, site::FaultSite, value; lanes=:all)
    v = (value != 0) ⊻ site.inv
    m = _lane_words(sim.W, lanes)
    e = sim.forces.entries
    for w in 1:sim.W
        m[w] == 0 && continue
        (c0, s0) = get(e, (site.idx, Int32(w)), (UInt64(0), UInt64(0)))
        e[(site.idx, Int32(w))] = (c0 | m[w], v ? (s0 | m[w]) : (s0 & ~m[w]))
    end
    sim.forces.dirty = true
    sim
end

"Remove the force on `site` in the given lanes."
function release!(sim::AbstractSim, site::FaultSite; lanes=:all)
    m = _lane_words(sim.W, lanes)
    e = sim.forces.entries
    for w in 1:sim.W
        k = (site.idx, Int32(w))
        haskey(e, k) || continue
        (c0, s0) = e[k]
        c1 = c0 & ~m[w]
        c1 == 0 ? delete!(e, k) : (e[k] = (c1, s0 & c1))
    end
    sim.forces.dirty = true
    sim
end

function clear_forces!(sim::AbstractSim)
    empty!(sim.forces.entries)
    sim.forces.dirty = true
    sim
end

# ---- traces -----------------------------------------------------------------------------------

"Recorded values of chosen signals at every observation point (once per `step!`)."
mutable struct Trace
    names::Vector{String}
    ranges::Vector{UnitRange{Int}}          # bits of each signal in `lits`, LSB first
    lits::Vector{Lit}
    frames::Vector{Matrix{UInt64}}          # per cycle: W x nbits
end
ncycles(t::Trace) = length(t.frames)

# ---- RAM model ----------------------------------------------------------------------------------
# Flat port descriptors so that the same per-word routine runs on CPU threads and in a GPU kernel.
# `lits` holds, per port, [enable, write enable, address bits, data-in bits, mask bits] (active high);
# `douts` the source index of every data-out bit (0: not connected).

mutable struct RamState
    name::String
    np::Int
    ab::Int
    width::Int
    nm::Int
    mask_bits::Int
    depth::Int
    lits::Vector{Lit}
    douts::Vector{Int32}
    mem::Matrix{UInt64}             # depth x lanes
    scratch::Matrix{UInt64}         # W x (np * width)
end

function _ram_states(c::CompiledNetlist, lanes::Int)::Vector{RamState}
    out = RamState[]
    W = lanes >> 6
    for mi in c.macros
        sp = mi.model
        sp === nothing && continue
        sp.width <= 64 || error("GateSim: RAM $(mi.name): width above 64 is not supported")
        ab = max(1, ceil(Int, log2(sp.depth)))
        nm = sp.mask_bits == 0 ? 0 : cld(sp.width, sp.mask_bits)
        pin(name) = get(mi.in_lits, name, LIT0)
        bus(name, n) = isempty(name) ? fill(LIT0, n) :
                       (n == 1 && haskey(mi.in_lits, name)) ? Lit[pin(name)] : Lit[pin(string(name, "[", k, "]")) for k in 0:n-1]
        lits = Lit[]; douts = Int32[]
        for p in sp.ports
            push!(lits, isempty(p.en) ? LIT1 : (pin(p.en) ⊻ (p.en_low ? LIT1 : LIT0)))
            push!(lits, isempty(p.we) ? LIT0 : (pin(p.we) ⊻ (p.we_low ? LIT1 : LIT0)))
            append!(lits, bus(p.addr, ab)); append!(lits, bus(p.din, sp.width))
            append!(lits, isempty(p.wmask) ? fill(LIT1, nm) : bus(p.wmask, nm))
            append!(douts, isempty(p.dout) ? zeros(Int32, sp.width) :
                           Int32[get(mi.out_idx, string(p.dout, "[", k, "]"), Int32(0)) for k in 0:sp.width-1])
        end
        push!(out, RamState(mi.name, length(sp.ports), ab, sp.width, nm, sp.mask_bits, sp.depth, lits, douts,
                            zeros(UInt64, sp.depth, lanes), zeros(UInt64, W, length(sp.ports) * sp.width)))
    end
    out
end

# One word (64 lanes) of one RAM at the clock edge: every port reads, then the write ports write.
# Touches only word `w` of V and of the scratch, and the lanes of that word in `mem`.
function _ram_word!(V, T, mem, lits, douts, np::Int, ab::Int, width::Int, nm::Int, mask_bits::Int, depth::Int, w::Int)
    stride = 2 + ab + width + nm
    one64 = UInt64(1)
    @inbounds begin
        for s in 1:np*width
            di = douts[s]
            T[w, s] = di == 0 ? UInt64(0) : V[w, di]
        end
        for b in 0:63
            lane = (w - 1) * 64 + b + 1
            for p in 0:np-1
                o = p * stride
                en = (_val(V, w, lits[o+1]) >> b) & one64
                we = (_val(V, w, lits[o+2]) >> b) & one64
                (en == one64 && we == 0) || continue
                a = 0
                for k in 1:ab
                    a |= Int((_val(V, w, lits[o+2+k]) >> b) & one64) << (k - 1)
                end
                a < depth || continue
                v = mem[a+1, lane]
                for k in 1:width
                    s = p * width + k
                    T[w, s] = (T[w, s] & ~(one64 << b)) | (((v >> (k - 1)) & one64) << b)
                end
            end
            for p in 0:np-1
                o = p * stride
                en = (_val(V, w, lits[o+1]) >> b) & one64
                we = (_val(V, w, lits[o+2]) >> b) & one64
                (en == one64 && we == one64) || continue
                a = 0
                for k in 1:ab
                    a |= Int((_val(V, w, lits[o+2+k]) >> b) & one64) << (k - 1)
                end
                a < depth || continue
                v = UInt64(0)
                for k in 1:width
                    v |= ((_val(V, w, lits[o+2+ab+k]) >> b) & one64) << (k - 1)
                end
                m = width == 64 ? typemax(UInt64) : (one64 << width) - one64
                if nm > 0
                    mm = UInt64(0)
                    for k in 1:nm
                        if (_val(V, w, lits[o+2+ab+width+k]) >> b) & one64 == one64
                            mm |= ((one64 << mask_bits) - one64) << ((k - 1) * mask_bits)
                        end
                    end
                    m &= mm
                end
                mem[a+1, lane] = (mem[a+1, lane] & ~m) | (v & m)
            end
        end
        for s in 1:np*width
            di = douts[s]
            di == 0 || (V[w, di] = T[w, s])
        end
    end
    nothing
end

# ---- CPU simulator ------------------------------------------------------------------------------
# The lanes are split into blocks of B words; a block is a contiguous B x nnodes slab that one thread
# takes through whole cycles, so with a block that fits the cache the values of a level are still
# there when the next level reads them. `V[w, node, block]`; global word (block-1)*B + w.

mutable struct CpuSim <: AbstractSim
    c::CompiledNetlist
    lanes::Int
    W::Int
    B::Int                          # words per block
    NB::Int                         # blocks
    V::Array{UInt64,3}
    tmp::Array{UInt64,3}            # B x nff x NB scratch for the two-phase register update
    cycle::Int
    evals::Int                      # combinational evaluations so far
    forces::ForceSet
    activity::Bool
    Vprev::Array{UInt64,3}
    toggles::Matrix{UInt64}         # nnodes x NB
    ones::Matrix{UInt64}
    act_cycles::Int
    rams::Vector{RamState}
    traces::Vector{Trace}
    nthreads::Int
end

const BACKENDS = Dict{Symbol,Any}()
"Register a simulator constructor `(c; lanes, activity, kwargs...) -> AbstractSim` under `name`."
register_backend!(name::Symbol, ctor) = (BACKENDS[name] = ctor)

"""
    Simulator(c; lanes=64, backend=:cpu, activity=false, threads=Threads.nthreads(), block_words=0)

Simulator for a compiled netlist with `lanes` independent stimulus lanes (rounded up to a multiple of 64).
All state starts at 0. `activity=true` counts toggles and ones per node at every `step!`.
The CPU backend splits the lanes into blocks of `block_words` 64-lane words (0: chosen from the
netlist size and the thread count) and runs one thread per block.
`backend=:cuda` needs `gpu/cuda_backend.jl`: `using CUDA; include(GateSim.cuda_backend_path())`.
"""
function Simulator(c::CompiledNetlist; lanes::Int=64, backend::Symbol=:cpu, kwargs...)
    haskey(BACKENDS, backend) || error("GateSim: backend :$(backend) is not loaded",
        backend === :cuda ? " (`using CUDA; include(GateSim.cuda_backend_path())`)" : "")
    BACKENDS[backend](c; lanes=lanes, kwargs...)
end

const BLOCK_BYTES = Ref(1 << 20)         # target size of one block of values

function _block_words(W::Int, nnodes::Int, nt::Int)::Int
    target = max(1, BLOCK_BYTES[] ÷ (8 * nnodes))
    nt > 1 && W >= nt && (target = min(target, W ÷ nt))
    b = min(target, W)
    while W % b != 0; b -= 1; end
    b
end

function CpuSim(c::CompiledNetlist; lanes::Int=64, activity::Bool=false, threads::Int=Threads.nthreads(), block_words::Int=0)
    W = cld(max(lanes, 1), 64)
    nt = clamp(threads, 1, Threads.nthreads())
    B = block_words > 0 ? block_words : _block_words(W, c.nnodes, nt)
    W % B == 0 || error("GateSim: block_words=$(B) does not divide the $(W) words of $(64W) lanes")
    NB = W ÷ B
    nact = activity ? c.nnodes : 0
    rams = _ram_states(c, 64W)
    for r in rams; r.scratch = zeros(UInt64, B, r.np * r.width * NB); end
    CpuSim(c, 64W, W, B, NB, zeros(UInt64, B, c.nnodes, NB), zeros(UInt64, B, length(c.ff_s) + length(c.la_s), NB), 0, 0, ForceSet(),
           activity, zeros(UInt64, activity ? B : 0, nact, activity ? NB : 0), zeros(UInt64, nact, NB), zeros(UInt64, nact, NB), 0,
           rams, Trace[], nt)
end
register_backend!(:cpu, CpuSim)

Base.show(io::IO, s::AbstractSim) = print(io, nameof(typeof(s)), "(", s.c.top, ", ", s.lanes, " lanes, cycle ", s.cycle, ")")

@inline _val(V::AbstractMatrix{UInt64}, w, l::Lit) = @inbounds V[w, (l>>1)%Int+1] ⊻ (zero(UInt64) - (l & LIT1) % UInt64)
@inline _blockv(sim::CpuSim, blk::Int) = @inbounds view(sim.V, :, :, blk)

# Kernels on a raw pointer to a block (B words per node). K words are loaded from both fan-ins before
# the store, so the compiler emits vector operations without alias checks.
@inline function _andk!(pn::Ptr{UInt64}, pa::Ptr{UInt64}, pb::Ptr{UInt64}, ma::UInt64, mb::UInt64, ::Val{K}) where {K}
    x = ntuple(w -> (unsafe_load(pa, w) ⊻ ma) & (unsafe_load(pb, w) ⊻ mb), Val(K))
    ntuple(w -> unsafe_store!(pn, x[w], w), Val(K))
    nothing
end
@inline function _xork!(pn::Ptr{UInt64}, pa::Ptr{UInt64}, pb::Ptr{UInt64}, ::Val{K}) where {K}
    x = ntuple(w -> unsafe_load(pa, w) ⊻ unsafe_load(pb, w), Val(K))
    ntuple(w -> unsafe_store!(pn, x[w], w), Val(K))
    nothing
end

# AND nodes lo:hi of a block at `p`
function _and_range!(p::Ptr{UInt64}, B::Int, fa::Vector{Lit}, fb::Vector{Lit}, lo::Int, hi::Int)
    sz = 8B
    @inbounds for n in lo:hi
        a = fa[n]; b = fb[n]
        pa = p + ((a >> 1) % Int) * sz; pb = p + ((b >> 1) % Int) * sz; pn = p + (n - 1) * sz
        ma = zero(UInt64) - (a & LIT1) % UInt64; mb = zero(UInt64) - (b & LIT1) % UInt64
        if B == 1
            _andk!(pn, pa, pb, ma, mb, Val(1))
        elseif B == 4
            _andk!(pn, pa, pb, ma, mb, Val(4))
        elseif B == 8
            _andk!(pn, pa, pb, ma, mb, Val(8))
        else
            off = 0
            while off + 8 <= B
                _andk!(pn + 8off, pa + 8off, pb + 8off, ma, mb, Val(8)); off += 8
            end
            if off + 4 <= B
                _andk!(pn + 8off, pa + 8off, pb + 8off, ma, mb, Val(4)); off += 4
            end
            if off + 2 <= B
                _andk!(pn + 8off, pa + 8off, pb + 8off, ma, mb, Val(2)); off += 2
            end
            while off < B
                _andk!(pn + 8off, pa + 8off, pb + 8off, ma, mb, Val(1)); off += 1
            end
        end
    end
    nothing
end

function _xor_range!(p::Ptr{UInt64}, B::Int, fa::Vector{Lit}, fb::Vector{Lit}, lo::Int, hi::Int)
    sz = 8B
    @inbounds for n in lo:hi
        pa = p + ((fa[n] >> 1) % Int) * sz; pb = p + ((fb[n] >> 1) % Int) * sz; pn = p + (n - 1) * sz
        off = 0
        while off + 8 <= B
            _xork!(pn + 8off, pa + 8off, pb + 8off, Val(8)); off += 8
        end
        if off + 4 <= B
            _xork!(pn + 8off, pa + 8off, pb + 8off, Val(4)); off += 4
        end
        if off + 2 <= B
            _xork!(pn + 8off, pa + 8off, pb + 8off, Val(2)); off += 2
        end
        while off < B
            _xork!(pn + 8off, pa + 8off, pb + 8off, Val(1)); off += 1
        end
    end
    nothing
end

# nodes lo:hi of level l (AND nodes up to xlo-1, XOR nodes from xlo)
@inline function _eval_range!(p::Ptr{UInt64}, B::Int, c::CompiledNetlist, lo::Int, hi::Int, xlo::Int)
    lo < xlo && _and_range!(p, B, c.fa, c.fb, lo, min(hi, xlo - 1))
    xlo <= hi && _xor_range!(p, B, c.fa, c.fb, max(lo, xlo), hi)
    nothing
end

# forces lo:hi of the compiled list that fall into the block starting after global word `woff`
function _apply_forces!(V::AbstractMatrix{UInt64}, f::ForceSet, lo::Int, hi::Int, woff::Int)
    B = size(V, 1)
    @inbounds for k in lo:hi
        w = Int(f.w[k]) - woff
        (1 <= w <= B) || continue
        i = Int(f.idx[k])
        V[w, i] = (V[w, i] & ~f.clr[k]) | f.set[k]
    end
    nothing
end

const LEVEL_THREAD_MIN = 1 << 18         # word operations in a level before threads split it (single-block runs)

function _level_threaded!(p::Ptr{UInt64}, B::Int, c::CompiledNetlist, lo::Int, hi::Int, xlo::Int, k::Int)
    n = hi - lo + 1
    Threads.@threads :static for t in 1:k
        _eval_range!(p, B, c, lo + (t - 1) * n ÷ k, lo + t * n ÷ k - 1, xlo)
    end
    nothing
end

function _eval!(sim::CpuSim, blk::Int)
    c = sim.c; f = sim.forces; B = sim.B
    lp = c.level_ptr; xp = c.xor_ptr
    hasf = !isempty(f.idx)
    woff = (blk - 1) * B
    split = sim.NB == 1 && sim.nthreads > 1
    Varr = sim.V
    GC.@preserve Varr begin
        p = pointer(Varr, (blk - 1) * B * c.nnodes + 1)
        for l in 1:length(lp)-1
            lo = lp[l]; hi = lp[l+1] - 1
            work = (hi - lo + 1) * B
            if split && work >= LEVEL_THREAD_MIN
                _level_threaded!(p, B, c, lo, hi, xp[l], min(sim.nthreads, work ÷ (LEVEL_THREAD_MIN >> 2)))
            else
                _eval_range!(p, B, c, lo, hi, xp[l])
            end
            hasf && _apply_forces!(_blockv(sim, blk), f, Int(f.lptr[l]), Int(f.lptr[l+1]) - 1, woff)
        end
    end
    nothing
end

_apply_source_forces!(sim::CpuSim, blk::Int) =
    isempty(sim.forces.idx) ? nothing : _apply_forces!(_blockv(sim, blk), sim.forces, 1, sim.forces.nsrc, (blk - 1) * sim.B)

# Asynchronous set / reset taken from sources: applied before the evaluation. Flops that share their
# set / reset literals are consecutive; a run whose set and reset are inactive in every lane is skipped.
function _async_pre!(sim::CpuSim, blk::Int)
    c = sim.c; V = _blockv(sim, blk); B = sim.B
    for _ in 1:c.async_passes
        lastc = typemax(Lit); lastp = typemax(Lit); active = false
        @inbounds for i in c.async_ff
            cl = c.ff_clr0[i]; pr = c.ff_pre0[i]
            if cl != lastc || pr != lastp
                lastc = cl; lastp = pr
                any = UInt64(0)
                for w in 1:B
                    any |= _val(V, w, pr) | _val(V, w, cl)
                end
                active = any != 0
            end
            active || continue
            s = Int(c.ff_s[i])
            for w in 1:B
                V[w, s] = (V[w, s] | _val(V, w, pr)) & ~_val(V, w, cl)
            end
        end
    end
    nothing
end

# Level-sensitive elements after an evaluation; true when a state bit changed. Forces on the state
# elements are re-applied before the comparison, so a forced bit never counts as a change.
function _level_update!(sim::CpuSim, blk::Int)::Bool
    c = sim.c; V = _blockv(sim, blk); T = @inbounds view(sim.tmp, :, :, blk)
    nff = length(c.ff_s)
    @inbounds for i in c.async_ff
        s = Int(c.ff_s[i]); cl = c.ff_clr[i]; pr = c.ff_pre[i]
        for w in 1:sim.B
            old = V[w, s]
            T[w, i] = old
            V[w, s] = (old | _val(V, w, pr)) & ~_val(V, w, cl)
        end
    end
    @inbounds for i in eachindex(c.la_s)
        s = Int(c.la_s[i])
        for w in 1:sim.B
            old = V[w, s]
            T[w, nff+i] = old
            e = _val(V, w, c.la_en[i])
            new = (e & _val(V, w, c.la_d[i])) | (~e & old)
            V[w, s] = (new | _val(V, w, c.la_pre[i])) & ~_val(V, w, c.la_clr[i])
        end
    end
    _apply_source_forces!(sim, blk)
    changed = UInt64(0)
    @inbounds for i in c.async_ff, w in 1:sim.B
        changed |= V[w, Int(c.ff_s[i])] ⊻ T[w, i]
    end
    @inbounds for i in eachindex(c.la_s), w in 1:sim.B
        changed |= V[w, Int(c.la_s[i])] ⊻ T[w, nff+i]
    end
    changed != 0
end

function _edge_compute!(sim::CpuSim, blk::Int, r::UnitRange{Int})
    c = sim.c; V = _blockv(sim, blk); T = @inbounds view(sim.tmp, :, :, blk)
    @inbounds for i in r
        s = Int(c.ff_s[i]); d = c.ff_d[i]; e = c.ff_en[i]; cl = c.ff_clr[i]; pr = c.ff_pre[i]
        for w in 1:sim.B
            en = _val(V, w, e)
            x = (en & _val(V, w, d)) | (~en & V[w, s])
            T[w, i] = (x | _val(V, w, pr)) & ~_val(V, w, cl)
        end
    end
    nothing
end

function _edge_commit!(sim::CpuSim, blk::Int, r::UnitRange{Int})
    c = sim.c; V = _blockv(sim, blk); T = @inbounds view(sim.tmp, :, :, blk)
    @inbounds for i in r
        s = Int(c.ff_s[i])
        for w in 1:sim.B
            V[w, s] = T[w, i]
        end
    end
    nothing
end

function _set_clocks!(sim::CpuSim, blk::Int, high::Bool)
    v = high ? typemax(UInt64) : UInt64(0)
    for i in sim.c.clock_idx, w in 1:sim.B
        @inbounds sim.V[w, i, blk] = v
    end
    nothing
end

function _observe_activity!(sim::CpuSim, blk::Int)
    V = _blockv(sim, blk); P = @inbounds view(sim.Vprev, :, :, blk)
    first = sim.act_cycles == 0
    @inbounds for n in 1:sim.c.nnodes
        t = 0; o = 0
        for w in 1:sim.B
            x = V[w, n]
            t += count_ones(x ⊻ P[w, n]); o += count_ones(x)
            P[w, n] = x
        end
        first || (sim.toggles[n, blk] += t % UInt64)
        sim.ones[n, blk] += o % UInt64
    end
    nothing
end

function _ram_edge!(sim::CpuSim, blk::Int)
    isempty(sim.rams) && return
    V = _blockv(sim, blk); B = sim.B
    for r in sim.rams
        ns = r.np * r.width
        T = @inbounds view(r.scratch, :, (blk-1)*ns+1:blk*ns)
        mem = @inbounds view(r.mem, :, (blk-1)*64B+1:blk*64B)
        for w in 1:B
            _ram_word!(V, T, mem, r.lits, r.douts, r.np, r.ab, r.width, r.nm, r.mask_bits, r.depth, w)
        end
    end
    nothing
end

function _random_block!(sim::CpuSim, blk::Int, idxs::Vector{Int32}, seed::UInt64, t::Int, same::Bool=false)
    V = _blockv(sim, blk); woff = (blk - 1) * sim.B
    @inbounds for i in idxs, w in 1:sim.B
        V[w, i] = same ? _rand_same(seed, i, t) : _rand_word(seed, i, woff + w, t)
    end
    nothing
end

# run `f(block)` for every block, one thread per block
function _foreach_ctx(f::F, sim::CpuSim) where {F}
    if sim.NB == 1
        f(1)
    elseif sim.nthreads == 1
        for blk in 1:sim.NB; f(blk); end
    else
        nt = min(sim.nthreads, sim.NB); NB = sim.NB
        Threads.@threads :static for t in 1:nt
            for blk in (t-1)*NB÷nt+1:t*NB÷nt
                f(blk)
            end
        end
    end
    nothing
end

# literal values as a W x n matrix (inversion applied)
function _read_lits(sim::CpuSim, lits::AbstractVector{Lit})::Matrix{UInt64}
    M = Matrix{UInt64}(undef, sim.W, length(lits))
    B = sim.B
    @inbounds for (j, l) in enumerate(lits)
        i = lit_index(l); m = zero(UInt64) - (l & LIT1) % UInt64
        for blk in 1:sim.NB, w in 1:B
            M[(blk-1)*B+w, j] = sim.V[w, i, blk] ⊻ m
        end
    end
    M
end

# write W x n words to source nodes
function _write_sources!(sim::CpuSim, idxs::AbstractVector{<:Integer}, M::AbstractMatrix{UInt64})
    B = sim.B
    @inbounds for (j, i) in enumerate(idxs), blk in 1:sim.NB, w in 1:B
        sim.V[w, i, blk] = M[(blk-1)*B+w, j]
    end
    nothing
end

@inline function _mix64(x::UInt64)
    x += 0x9e3779b97f4a7c15
    x = (x ⊻ (x >> 30)) * 0xbf58476d1ce4e5b9
    x = (x ⊻ (x >> 27)) * 0x94d049bb133111eb
    x ⊻ (x >> 31)
end
"Random word of node `i`, word `w`, cycle `t`: the same on every backend."
@inline _rand_word(seed::UInt64, i, w, t) = _mix64(_mix64(seed + (i % UInt64) << 20 + (w % UInt64)) ⊻ ((t % UInt64) * 0xd1342543de82ef95))

"One random bit per node and cycle, replicated over all lanes (all-ones or all-zeros word)."
@inline _rand_same(seed::UInt64, i, t) = zero(UInt64) - (_rand_word(seed, i, 0, t) & UInt64(1))

_random_sources!(sim::CpuSim, idxs::Vector{Int32}, seed::UInt64, same::Bool=false) =
    _foreach_ctx(blk -> _random_block!(sim, blk, idxs, seed, sim.cycle, same), sim)

function _reset_state!(sim::CpuSim)
    fill!(sim.V, 0)
    for r in sim.rams; fill!(r.mem, 0); end
    nothing
end

_sync_forces!(sim::CpuSim) = sim.forces.dirty ? (_compile_forces!(sim.forces, sim.c); nothing) : nothing

# ---- driver (all backends) ------------------------------------------------------------------------
# The cycle is written once over the backend primitives. `ctx` is what a primitive works on: one lane
# block on the CPU (blocks run in parallel), the whole device state (`nothing`) on a GPU.

const SETTLE_MAX = 64

function _settle!(sim::AbstractSim, ctx)
    c = sim.c
    isempty(c.async_ff) || _async_pre!(sim, ctx)
    _apply_source_forces!(sim, ctx)
    _eval!(sim, ctx)
    if c.need_settle || (!isempty(sim.forces) && !isempty(c.async_ff))
        for it in 1:SETTLE_MAX
            _level_update!(sim, ctx) || break
            _eval!(sim, ctx)
            it == SETTLE_MAX && @warn "GateSim: level-sensitive logic did not settle in $(SETTLE_MAX) passes (oscillation?)" maxlog = 1
        end
    end
    nothing
end

# one clock cycle of one context, without trace sampling
function _cycle!(sim::AbstractSim, ctx, negs::Vector{UnitRange{Int}}, pos::Vector{UnitRange{Int}})
    c = sim.c
    if c.two_phase || !isempty(negs)
        c.two_phase && _set_clocks!(sim, ctx, true)
        _settle!(sim, ctx)
        for r in negs; _edge_compute!(sim, ctx, r); end
        for r in negs; _edge_commit!(sim, ctx, r); end
        c.two_phase && _set_clocks!(sim, ctx, false)
    end
    _settle!(sim, ctx)
    sim.activity && _observe_activity!(sim, ctx)
    for r in pos; _edge_compute!(sim, ctx, r); end
    _ram_edge!(sim, ctx)
    for r in pos; _edge_commit!(sim, ctx, r); end
    nothing
end

function _edge_ranges(c::CompiledNetlist, neg::Bool)
    UnitRange{Int}[g.range for g in c.groups if g.negedge == neg]
end
_nevals(c::CompiledNetlist) = (c.two_phase || any(g -> g.negedge, c.groups)) ? 2 : 1

function _sample_traces!(sim::AbstractSim)
    for t in sim.traces
        push!(t.frames, _read_lits(sim, t.lits))
    end
    nothing
end

"""
    step!(sim)

One clock cycle of every clock: the inputs set since the last step are taken as applied just after
the rising edge. Falling-edge flops (if any) update, the logic settles, traces and activity are
sampled (the values a testbench sees just before the next rising edge), then rising-edge flops and
RAMs update. With traces attached the sample is taken after the edge of the cycle has been applied to
the state elements, so a traced register shows its next value; ports and nets show the sampled one.
"""
function step!(sim::AbstractSim)
    c = sim.c
    _sync_forces!(sim)
    negs = _edge_ranges(c, true); pos = _edge_ranges(c, false)
    if isempty(sim.traces)
        _foreach_ctx(ctx -> _cycle!(sim, ctx, negs, pos), sim)
    else                                        # sample between the evaluation and the edge
        _foreach_ctx(sim) do ctx
            if c.two_phase || !isempty(negs)
                c.two_phase && _set_clocks!(sim, ctx, true)
                _settle!(sim, ctx)
                for r in negs; _edge_compute!(sim, ctx, r); end
                for r in negs; _edge_commit!(sim, ctx, r); end
                c.two_phase && _set_clocks!(sim, ctx, false)
            end
            _settle!(sim, ctx)
            sim.activity && _observe_activity!(sim, ctx)
        end
        _sample_traces!(sim)
        _foreach_ctx(sim) do ctx
            for r in pos; _edge_compute!(sim, ctx, r); end
            _ram_edge!(sim, ctx)
            for r in pos; _edge_commit!(sim, ctx, r); end
        end
    end
    sim.activity && (sim.act_cycles += 1)
    sim.evals += _nevals(c)
    sim.cycle += 1
    sim
end

"Evaluate the combinational logic for the current inputs and state (no clock edge)."
function eval!(sim::AbstractSim)
    _sync_forces!(sim)
    _foreach_ctx(ctx -> _settle!(sim, ctx), sim)
    sim.evals += 1
    sim
end

"""
    clock_edge!(sim, clock, edge=:pos)

Multi-clock designs: evaluate, then update only the flops on `edge` of `clock`. No sampling; call
`observe!` where the traces should be taken. RAM models are not clocked by this call.
"""
function clock_edge!(sim::AbstractSim, clock::AbstractString, edge::Symbol=:pos)
    c = sim.c
    k = findfirst(==(String(clock)), c.clocks)
    k === nothing && error("GateSim: no clock '$(clock)' (clocks: $(c.clocks))")
    rs = UnitRange{Int}[g.range for g in c.groups if g.clock == k && g.negedge == (edge === :neg)]
    _sync_forces!(sim)
    _foreach_ctx(sim) do ctx
        _settle!(sim, ctx)
        for r in rs; _edge_compute!(sim, ctx, r); end
        for r in rs; _edge_commit!(sim, ctx, r); end
    end
    sim.evals += 1
    sim
end

"Sample traces and activity now (after `eval!`); `step!` does this itself."
function observe!(sim::AbstractSim)
    if sim.activity
        _foreach_ctx(ctx -> _observe_activity!(sim, ctx), sim)
        sim.act_cycles += 1
    end
    _sample_traces!(sim)
    sim
end

"Set every node, state element and RAM word to 0 and restart the cycle count (forces and traces are kept)."
function reset_state!(sim::AbstractSim)
    _reset_state!(sim)
    sim.cycle = 0
    sim
end

# ---- signals -------------------------------------------------------------------------------------

"""
    signal_lits(c, name) -> Vector{Lit}

Literals of a port bus (`"start_a"`), of one bit of any net (`"start_a[3]"`, `"u1.n42"`), of a register
by cell name (its state), or of a macro pin (`"ram0.dout0[5]"`), least significant bit first.
"""
function signal_lits(c::CompiledNetlist, name::AbstractString)::Vector{Lit}
    nm = String(name)
    b = get(c.buses, nm, nothing)
    b === nothing || return b
    id = get(c.netid, nm, Int32(0))
    id != 0 && return Lit[c.net_lit[id]]
    # bus of an internal net: name[k] for k = 0, 1, ...
    if haskey(c.netid, nm * "[0]")
        out = Lit[]
        k = 0
        while (id = get(c.netid, string(nm, "[", k, "]"), Int32(0))) != 0
            push!(out, c.net_lit[id]); k += 1
        end
        return out
    end
    k = findfirst(==(nm), c.ff_name)
    k === nothing || return Lit[Lit((c.ff_s[k] - 1) << 1)]
    k = findfirst(==(nm), c.la_name)
    k === nothing || return Lit[Lit((c.la_s[k] - 1) << 1)]
    for m in c.macros
        startswith(nm, m.name * ".") || continue
        pin = nm[length(m.name)+2:end]
        haskey(m.out_idx, pin) && return Lit[Lit((m.out_idx[pin] - 1) << 1)]
        haskey(m.in_lits, pin) && return Lit[m.in_lits[pin]]
    end
    error("GateSim: no signal '$(nm)'")
end

function _source_idxs(c::CompiledNetlist, name::AbstractString)
    lits = signal_lits(c, name)
    for l in lits
        (l > LIT1 && lit_index(l) <= c.nsrc) ||
            error("GateSim: '$(name)' is not an input, state element or macro output (it is driven by logic or tied)")
    end
    lits
end

"""
    poke!(sim, name, value)            # the same value in every lane
    poke!(sim, name, values::Vector)   # one value per lane

Set an input port, one input bit, a register or a black-box macro output.
"""
function poke!(sim::AbstractSim, name::AbstractString, value::Integer)
    lits = _source_idxs(sim.c, name)
    M = Matrix{UInt64}(undef, sim.W, length(lits))
    for (k, l) in enumerate(lits)
        bit = isodd(value >> (k - 1)) ⊻ lit_inv(l)
        M[:, k] .= bit ? typemax(UInt64) : UInt64(0)
    end
    _write_sources!(sim, Int[lit_index(l) for l in lits], M)
    sim
end
function poke!(sim::AbstractSim, name::AbstractString, values::AbstractVector{<:Integer})
    lits = _source_idxs(sim.c, name)
    length(values) == sim.lanes || error("GateSim: poke! needs $(sim.lanes) values (one per lane), got $(length(values))")
    M = zeros(UInt64, sim.W, length(lits))
    for (k, l) in enumerate(lits)
        inv = lit_inv(l)
        @inbounds for lane in 1:sim.lanes
            bit = isodd(values[lane] >> (k - 1)) ⊻ inv
            bit && (M[(lane-1)>>6+1, k] |= UInt64(1) << ((lane - 1) & 63))
        end
    end
    _write_sources!(sim, Int[lit_index(l) for l in lits], M)
    sim
end

"Bit planes of a signal: a W x nbits matrix, column k is bit k-1 across the lanes."
peek_words(sim::AbstractSim, name::AbstractString) = _read_lits(sim, signal_lits(sim.c, name))

function _lane_values(M::Matrix{UInt64}, lanes::Int)
    nb = size(M, 2)
    T = nb <= 64 ? UInt64 : BigInt
    out = T === UInt64 ? zeros(UInt64, lanes) : BigInt[BigInt(0) for _ in 1:lanes]
    @inbounds for k in 1:nb, lane in 1:lanes
        if (M[(lane-1)>>6+1, k] >> ((lane - 1) & 63)) & 1 == 1
            out[lane] |= one(T) << (k - 1)
        end
    end
    out
end

"""
    peek(sim, name)        -> Vector (one value per lane; UInt64 up to 64 bits, BigInt above)
    peek(sim, name, lane)  -> value in one lane

Values as of the last evaluation (`eval!`, or the sample point of the last `step!` for logic; state
elements show their value after the clock edge).
"""
peek(sim::AbstractSim, name::AbstractString) = _lane_values(peek_words(sim, name), sim.lanes)
peek(sim::AbstractSim, name::AbstractString, lane::Integer) = peek(sim, name)[lane]

"Input ports that are not clocks."
data_inputs(c::CompiledNetlist) = String[k for (k, d) in c.bus_dir if d !== :output && !(k in c.clocks)]

"""
    randomize!(sim, names=data_inputs(sim.c); seed=1)

Fill the named inputs with pseudo-random bits that depend only on (seed, node, word, cycle): every
backend produces the same stimulus. `same=true` gives every lane the same random vector (what a
fault simulation needs: one stimulus, a different fault per lane).
"""
function randomize!(sim::AbstractSim, names=data_inputs(sim.c); seed::Integer=1, same::Bool=false)
    _random_sources!(sim, _random_idxs(sim.c, names), UInt64(seed), same)
    sim
end
function _random_idxs(c::CompiledNetlist, names)
    idxs = Int32[]
    for nm in names, l in _source_idxs(c, nm)
        push!(idxs, Int32(lit_index(l)))
    end
    unique!(idxs)
end

"""
    run!(sim, n; random=nothing, seed=1)

`n` cycles. `random` is a list of input names to re-randomize before every cycle (`:data` for all
non-clock inputs); other inputs keep their values. Without traces the CPU backend takes each lane
block through all `n` cycles on its own thread.
"""
function run!(sim::AbstractSim, n::Integer; random=nothing, seed::Integer=1)
    idxs = random === nothing ? Int32[] : _random_idxs(sim.c, random === :data ? data_inputs(sim.c) : random)
    for _ in 1:n
        isempty(idxs) || _random_sources!(sim, idxs, UInt64(seed))
        step!(sim)
    end
    sim
end
function run!(sim::CpuSim, n::Integer; random=nothing, seed::Integer=1)
    c = sim.c
    idxs = random === nothing ? Int32[] : _random_idxs(c, random === :data ? data_inputs(c) : random)
    if !isempty(sim.traces) || sim.NB == 1
        for _ in 1:n
            isempty(idxs) || _random_sources!(sim, idxs, UInt64(seed))
            step!(sim)
        end
        return sim
    end
    if sim.activity && sim.act_cycles == 0 && n > 0      # the first activity sample has no predecessor
        isempty(idxs) || _random_sources!(sim, idxs, UInt64(seed))
        step!(sim)
        n -= 1
    end
    _sync_forces!(sim)
    negs = _edge_ranges(c, true); pos = _edge_ranges(c, false)
    t0 = sim.cycle; sd = UInt64(seed)
    _foreach_ctx(sim) do blk
        for k in 0:n-1
            isempty(idxs) || _random_block!(sim, blk, idxs, sd, t0 + k)
            _cycle!(sim, blk, negs, pos)
        end
    end
    sim.activity && (sim.act_cycles += n)
    sim.evals += n * _nevals(c)
    sim.cycle += n
    sim
end

"Hash of all primary outputs and state elements over all lanes (to compare runs and backends)."
function signature(sim::AbstractSim)::UInt64
    c = sim.c
    lits = Lit[p.second for p in c.outputs]
    for s in c.ff_s; push!(lits, Lit((s - 1) << 1)); end
    for s in c.la_s; push!(lits, Lit((s - 1) << 1)); end
    M = _read_lits(sim, lits)
    h = UInt64(0x6a09e667f3bcc908)
    @inbounds for x in M
        h = _mix64(h ⊻ x)
    end
    h
end

# ---- detection (fault simulation) ------------------------------------------------------------------

"Literals a tester observes: primary outputs, plus the next-state inputs of all flops with `state=true` (full scan)."
function observe_lits(c::CompiledNetlist; state::Bool=false)::Vector{Lit}
    lits = Lit[p.second for p in c.outputs]
    state && append!(lits, c.ff_d)
    unique!(lits)
end

"""
    mismatch_lanes(sim, lits=observe_lits(sim.c); ref=1) -> Vector{UInt64}

Mask words (bit = lane) of the lanes in which any of `lits` differs from lane `ref` at the last
evaluation. With the good machine in lane `ref` and faults forced in the other lanes, these are the
faults detected in this cycle.
"""
function mismatch_lanes(sim::AbstractSim, lits::AbstractVector{Lit}=observe_lits(sim.c); ref::Integer=1)
    M = _read_lits(sim, lits)
    acc = zeros(UInt64, sim.W)
    rw = (ref - 1) >> 6 + 1; rb = (ref - 1) & 63
    @inbounds for k in axes(M, 2)
        g = zero(UInt64) - ((M[rw, k] >> rb) & 1)
        for w in 1:sim.W
            acc[w] |= M[w, k] ⊻ g
        end
    end
    acc
end

"Lane numbers set in mask words."
function lanes_of(mask::AbstractVector{UInt64})::Vector{Int}
    out = Int[]
    for (w, x) in enumerate(mask)
        while x != 0
            push!(out, (w - 1) * 64 + trailing_zeros(x) + 1)
            x &= x - 1
        end
    end
    out
end
