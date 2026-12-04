#!/usr/bin/env julia
# GateSim campaign: cycle accuracy of the CPU and CUDA backends on a set of mapped netlists, with random
# and directed stimulus, design-specific checks where the expected result is known, and stuck-at fault
# simulation through the fault hook.
#
#   julia -t auto --project=. examples/gatesim/campaign/campaign.jl <manifest.tsv> <netlist_dir> <out.tsv>
#         [--backend cpu,cuda] [--iverilog] [--only regex] [--max-nodes N] [--min-nodes N] [--tests random,directed,dedicated,scale,fault]
#         [--lanes 256] [--cycles 200] [--faults 2046] [--fault-cycles 96] [--scale-lanes 64,4096] [--resume]
#
# The stimulus depends only on port names, lane and cycle (never on node numbers or on Julia's hash), so
# the hashes of two hosts can be compared; within one process the backends are compared word by word in
# every cycle (all outputs and all state elements).
using JuliaXLS
using Printf
const GS = JuliaXLS.GateSim

arg(name, default) = (i = findfirst(==(name), ARGS); i === nothing ? default : ARGS[i+1])
flag(name) = name in ARGS
const BACKENDS = Symbol.(split(arg("--backend", "cpu"), ","))
if :cuda in BACKENDS
    @eval using CUDA
    include(GS.cuda_backend_path())
end
gsync(b::Symbol) = b === :cuda ? (Main.CUDA.synchronize(); nothing) : nothing

const LIB = get(ENV, "GATESIM_LIBERTY", joinpath(@__DIR__, "..", "..", "..", "tech", "sky130", "sky130_fd_sc_hd__tt_025C_1v80.lib"))
const mix = GS._mix64
fnv(s::AbstractString) = foldl((h, b) -> (h ⊻ UInt64(b)) * 0x00000100000001b3, codeunits(s); init=0xcbf29ce484222325)

# ---- inputs of a compiled netlist, by name -----------------------------------------------------------
struct Plan
    c::GS.CompiledNetlist
    ports::Vector{Pair{String,Int}}        # every non-clock input port (name, width), header order
    pport::Vector{Int}                     # per driven bit: index into `ports`
    pbit::Vector{Int}                      # per driven bit: bit position in its port
    h::Vector{UInt64}                      # per driven bit: hash of "port[bit]"
    idx::Vector{Int}                       # per driven bit: source node
    inv::Vector{Bool}
    reset::Union{Nothing,Tuple{Int,Int}}   # (driven-bit index, active value)
    outlits::Vector{GS.Lit}
    statelits::Vector{GS.Lit}
    hstate::Vector{UInt64}
end

function Plan(c::GS.CompiledNetlist, reset::AbstractString)
    pl = GS.port_lists(c)
    pport = Int[]; pbit = Int[]; h = UInt64[]; idx = Int[]; inv = Bool[]
    for (pi, (nm, _)) in enumerate(pl.inputs)
        lits = GS.signal_lits(c, nm)
        for (k, l) in enumerate(lits)
            (l > GS.LIT1 && GS.lit_index(l) <= c.nsrc) || continue         # an input that drives nothing
            push!(pport, pi); push!(pbit, k - 1); push!(h, fnv(string(nm, "[", k - 1, "]")))
            push!(idx, GS.lit_index(l)); push!(inv, GS.lit_inv(l))
        end
    end
    rs = nothing
    if reset != "-"
        (rn, ra) = split(reset, ":")
        pi = findfirst(p -> p.first == rn, pl.inputs)
        j = pi === nothing ? nothing : findfirst(==(pi), pport)
        j === nothing || (rs = (j, parse(Int, ra)))
    end
    outl = GS.Lit[p.second for p in c.outputs]
    stl = GS.Lit[GS.Lit((s - 1) << 1) for s in vcat(c.ff_s, c.la_s)]
    hs = UInt64[fnv(n) for n in vcat(c.ff_name, c.la_name)]
    Plan(c, pl.inputs, pport, pbit, h, idx, inv, rs, outl, stl, hs)
end

const RESET_CYCLES = 2

# logical input words of cycle k (W x bits); `mode` is :random, :directed or :same (one random vector in all lanes)
function stim_words!(M::Matrix{UInt64}, p::Plan, mode::Symbol, seed::UInt64, k::Int, lanes::Int; pulses::Bool=true)
    W = size(M, 1)
    nb = length(p.h); np = length(p.ports)
    rj = p.reset === nothing ? 0 : p.reset[1]
    @inbounds for j in 1:nb
        if j == rj
            act = p.reset[2] == 1
            for w in 1:W
                x = UInt64(0)                              # lanes in which the reset is active
                if k <= RESET_CYCLES
                    x = typemax(UInt64)
                elseif mode === :random && pulses
                    x = typemax(UInt64)
                    for r in 1:6; x &= mix(mix(seed ⊻ p.h[j] ⊻ UInt64(r)) ⊻ (UInt64(w) * 0x9e3779b97f4a7c15 + UInt64(k) * 0xd1342543de82ef95)); end
                end
                M[w, j] = act ? x : ~x
            end
        elseif mode === :random
            b = mix(seed ⊻ p.h[j])
            for w in 1:W
                M[w, j] = mix(b ⊻ (UInt64(w) * 0x9e3779b97f4a7c15 + UInt64(k) * 0xd1342543de82ef95))
            end
        elseif mode === :same
            bit = mix(mix(seed ⊻ p.h[j]) ⊻ (UInt64(k) * 0xd1342543de82ef95)) & 1
            for w in 1:W; M[w, j] = zero(UInt64) - bit; end
        else
            kk = k - RESET_CYCLES - 1
            pi = p.pport[j]; pb = p.pbit[j]; pw = p.ports[pi].second
            for w in 1:W
                x = UInt64(0)
                for b in 0:63
                    l = (w - 1) * 64 + b
                    l < lanes || break
                    g = l >> 3
                    prog = l & 7
                    bit = if kk < 0
                        false
                    elseif prog == 0
                        isodd(kk >> 2)                                           # all zeros / all ones
                    elseif prog == 1
                        j - 1 == (kk + g) % nb                                   # walking one over all input bits
                    elseif prog == 2
                        j - 1 != (kk + g) % nb                                   # walking zero
                    elseif prog == 3
                        isodd(j + kk + g)                                        # checkerboard, phase per lane group
                    elseif prog == 4
                        pb < 64 && isodd((UInt64(kk) * UInt64(g + 1) + UInt64(pi)) >> pb)   # a counter per port
                    elseif prog == 5
                        isodd(kk >> (pb % 8 + g % 3))                            # binary sweep, slow bits high
                    elseif prog == 6
                        pi - 1 == (kk + g) % np                                  # one port all ones
                    else
                        sel = (kk + pi + g) % 6                                  # corner values per port
                        sel == 0 ? false : sel == 1 ? pb == 0 : sel == 2 ? true : sel == 3 ? pb != 0 :
                        sel == 4 ? pb == pw - 1 : pb != pw - 1
                    end
                    bit && (x |= UInt64(1) << b)
                end
                M[w, j] = x
            end
        end
    end
    M
end

function write_inputs!(sim, p::Plan, M::Matrix{UInt64}, S::Matrix{UInt64})
    @inbounds for j in axes(M, 2)
        m = p.inv[j] ? typemax(UInt64) : UInt64(0)
        for w in axes(M, 1); S[w, j] = M[w, j] ⊻ m; end
    end
    isempty(p.idx) || GS._write_sources!(sim, p.idx, S)
    nothing
end

# value of every input port in one lane (for the Icarus Verilog reference)
function lane_values!(dst::Dict{String,Vector{BigInt}}, p::Plan, M::Matrix{UInt64}, lane::Int)
    w = (lane - 1) >> 6 + 1; b = (lane - 1) & 63
    vals = [BigInt(0) for _ in p.ports]
    @inbounds for j in eachindex(p.h)
        ((M[w, j] >> b) & 1) == 1 && (vals[p.pport[j]] |= BigInt(1) << p.pbit[j])
    end
    for (pi, (nm, _)) in enumerate(p.ports); push!(dst[nm], vals[pi]); end
end

function hash_words(h::UInt64, M::Matrix{UInt64})
    @inbounds for x in M; h = mix(h ⊻ x); end
    h
end
# independent of the order of the state elements
function hash_state(h::UInt64, M::Matrix{UInt64}, hs::Vector{UInt64})
    acc = UInt64(0)
    @inbounds for j in axes(M, 2), w in axes(M, 1)
        acc += mix(hs[j] ⊻ mix(M[w, j] + UInt64(w)))
    end
    mix(h ⊻ acc)
end

mutable struct Run
    backend::Symbol
    sim::Any
    trace::Any
    out_hash::UInt64
    state_hash::UInt64
    seconds::Float64
    bad_cycles::Int
    first_bad::Int
    bad_bits::Int
end

"""
One stimulus program on every backend, compared with the first backend in every cycle (outputs at the
sample point, state after the clock edge). `keep` keeps the output frames of the first backend.
"""
function run_stim(p::Plan, mode::Symbol; lanes::Int, cycles::Int, seed::UInt64, backends=BACKENDS, keep::Bool=false, ivlanes::Int=0)
    c = p.c
    runs = Run[]
    for b in backends
        s = GS.Simulator(c; lanes=lanes, backend=b)
        push!(runs, Run(b, s, GS.watch!(s, :outputs), UInt64(1), UInt64(2), 0.0, 0, 0, 0))
    end
    W = runs[1].sim.W
    M = zeros(UInt64, W, length(p.h)); S = similar(M)
    stims = [Dict{String,Vector{BigInt}}(nm => BigInt[] for (nm, _) in p.ports) for _ in 1:ivlanes]
    frames = Matrix{UInt64}[]
    for k in 1:cycles
        stim_words!(M, p, mode, seed, k, lanes)
        for l in 1:ivlanes; lane_values!(stims[l], p, M, l); end
        ref_o = nothing; ref_s = nothing
        for (ri, r) in enumerate(runs)
            t0 = time_ns()
            write_inputs!(r.sim, p, M, S)
            GS.step!(r.sim)
            o = r.trace.frames[end]; empty!(r.trace.frames)
            st = isempty(p.statelits) ? zeros(UInt64, W, 0) : GS._read_lits(r.sim, p.statelits)
            r.seconds += (time_ns() - t0) / 1e9
            r.out_hash = hash_words(r.out_hash, o)
            r.state_hash = hash_state(r.state_hash, st, p.hstate)
            if ri == 1
                ref_o = o; ref_s = st
                keep && push!(frames, o)
            else
                nb = 0
                @inbounds for i in eachindex(o); nb += count_ones(o[i] ⊻ ref_o[i]); end
                @inbounds for i in eachindex(st); nb += count_ones(st[i] ⊻ ref_s[i]); end
                if nb > 0
                    r.bad_cycles += 1; r.bad_bits += nb
                    r.first_bad == 0 && (r.first_bad = k)
                end
            end
        end
    end
    bits = cycles * lanes * (length(p.outlits) + length(p.statelits))
    (runs=runs, bits=bits, stims=stims, frames=frames)
end

# ---- output ------------------------------------------------------------------------------------------
const HEADER = ("design", "test", "backend", "lanes", "cycles", "status", "bits", "bad_cycles", "first_bad", "bad_bits", "out_hash", "state_hash",
                "seconds", "cycles_per_s", "detail")
function emit(io, design, test, backend, lanes, cycles, status, bits, badc, first, badb, oh, sh, secs, detail)
    cps = secs > 0 ? cycles / secs : 0.0
    println(io, join((design, test, backend, lanes, cycles, status, bits, badc, first, badb, string(oh, base=16), string(sh, base=16),
                      @sprintf("%.3f", secs), @sprintf("%.1f", cps), replace(String(detail), r"[\t\n]" => " ")), '\t'))
    flush(io)
    @printf("  %-10s %-8s lanes %-6d cycles %-6d %-5s %s\n", test, backend, lanes, cycles, status, detail)
end

function emit_runs(io, design, test, res, lanes, cycles; extra="")
    for (ri, r) in enumerate(res.runs)
        st = ri == 1 ? "ref" : r.bad_cycles == 0 ? "pass" : "FAIL"
        d = ri == 1 ? "reference backend" * extra : r.bad_cycles == 0 ? "equal to $(res.runs[1].backend) in every cycle" :
            "$(r.bad_cycles) cycles differ, first at $(r.first_bad)"
        emit(io, design, test, r.backend, lanes, cycles, st, res.bits, r.bad_cycles, r.first_bad, r.bad_bits, r.out_hash, r.state_hash, r.seconds, d)
    end
end

# compare kept output frames of lanes 1..n with Icarus Verilog
function iverilog_check(io, design, test, p::Plan, res, netlist::String, models::String, wd::String, cycles::Int)
    n = length(res.stims)
    c = p.c
    pl = GS.port_lists(c)
    t0 = time()
    refs = try
        GS.iverilog_trace([netlist, models], c.top, pl.inputs, pl.outputs, c.clocks, res.stims; workdir=wd)
    catch e
        emit(io, design, test, "iverilog", n, cycles, "skip", 0, 0, 0, 0, UInt64(0), UInt64(0), time() - t0, first(sprint(showerror, e), 200))
        return
    end
    names = String[]; ranges = UnitRange{Int}[]; off = 0
    seen = Set{String}()
    for (bit, _) in c.outputs
        b = GS._split_bit(bit)[1]
        (b in seen) && continue
        push!(seen, b); w = length(c.buses[b])
        push!(names, b); push!(ranges, off+1:off+w); off += w
    end
    tr = GS.Trace(names, ranges, GS.Lit[], res.frames)
    bad = 0; first_bad = 0; nb = 0; nx = 0
    for (lane, (vals, care)) in enumerate(refs)
        for m in GS.compare_traces(tr, vals; lane=lane, care=care)
            bad += 1; (first_bad == 0 || m.cycle < first_bad) && (first_bad = m.cycle)
        end
        for (nm, w) in pl.outputs, k in 1:length(care[nm])
            cb = count_ones(care[nm][k]); nb += cb; nx += w - cb
        end
    end
    emit(io, design, test, "iverilog", n, cycles, bad == 0 ? "pass" : "FAIL", nb, bad, first_bad, 0, UInt64(0), UInt64(0), time() - t0,
         bad == 0 ? "$(nb) output bits equal, $(nx) unknown in the reference" : "$(bad) values differ, first at cycle $(first_bad)")
end

# ---- design-specific checks ---------------------------------------------------------------------------
lane_ok(v) = count(identity, v)

function dedicated_gcd(sim, kind::String, lanes::Int)
    a = UInt64[]; b = UInt64[]; want = UInt64[]
    for l in 1:lanes
        g = 1 + (mix(UInt64(l)) % 1200); x = 1 + (mix(UInt64(l) + 77) % 40); y = 1 + (mix(UInt64(l) + 991) % 40)
        l == 1 && ((g, x, y) = (1, 1, 1)); l == 2 && ((g, x, y) = (1638, 40, 1)); l == 3 && ((g, x, y) = (65535, 1, 1))
        push!(a, g * x); push!(b, g * y); push!(want, g * gcd(x, y))
    end
    (st, en, pa, pb, done, res) = kind == "gcd_bj" ? ("", "start_enable", "start_a", "start_b", "result_ready", "result_value") :
                                                     ("", "start", "a", "b", "done", "result")
    GS.poke!(sim, "rst_n", 0); GS.poke!(sim, en, 0); GS.step!(sim); GS.step!(sim); GS.poke!(sim, "rst_n", 1); GS.step!(sim)
    GS.poke!(sim, pa, a); GS.poke!(sim, pb, b); GS.poke!(sim, en, 1); GS.step!(sim); GS.poke!(sim, en, 0)
    got = zeros(UInt64, lanes); fin = falses(lanes); n = 4
    for _ in 1:400
        GS.eval!(sim)
        d = GS.peek(sim, done); r = GS.peek(sim, res)
        for l in 1:lanes
            if !fin[l] && d[l] == 1; fin[l] = true; got[l] = r[l]; end
        end
        all(fin) && break
        GS.step!(sim); n += 1
    end
    ok = count(l -> fin[l] && got[l] == want[l], 1:lanes)
    (ok=ok, total=lanes, cycles=n, detail="gcd of $(lanes) operand pairs against Base.gcd: $(ok) correct, $(count(fin)) finished")
end

function dedicated_mac(sim, lanes::Int, cycles::Int)
    corner = Int64[0, 1, -1, 32767, -32768, 2, -2, 255, 256, 12345, -12345]
    pick(l, k, s) = (r = mix(UInt64(l) * 1000003 + UInt64(k) * 7919 + UInt64(s)); r % 3 == 0 ? corner[1+(r>>8)%length(corner)] : Int64(((r >> 16) % UInt16) % Int16))
    names = ["a0", "w0", "a1", "w1", "a2", "w2", "a3", "w3"]
    GS.poke!(sim, "rst_n", 0); GS.step!(sim); GS.step!(sim); GS.poke!(sim, "rst_n", 1)
    ok = 0; total = 0
    prev = nothing
    for k in 1:cycles
        vals = [Int64[pick(l, k, s) for l in 1:lanes] for s in 1:8]
        bias = Int64[Int64(((mix(UInt64(l) * 31 + UInt64(k)) >> 7) % UInt32) % Int32) for l in 1:lanes]
        for (s, nm) in enumerate(names); GS.poke!(sim, nm, UInt64[UInt64(v & 0xffff) for v in vals[s]]); end
        GS.poke!(sim, "bias", UInt64[UInt64(v & 0xffffffff) for v in bias])
        GS.eval!(sim)
        if prev !== nothing
            got = GS.peek(sim, "out")
            for l in 1:lanes
                total += 1; got[l] == prev[l] && (ok += 1)
            end
        end
        prev = map(1:lanes) do l
            u = ((bias[l] + sum(vals[2i-1][l] * vals[2i][l] for i in 1:4)) & 0xffffffff) % UInt32      # 32-bit wrap
            reinterpret(Int32, u) > 0 ? UInt64(u) : UInt64(0)
        end
        GS.step!(sim)
    end
    (ok=ok, total=total, cycles=cycles + 2, detail="relu(bias + sum a*w) against a Julia model: $(ok) of $(total) results correct")
end

function dedicated_closed(sim, rst::String, ncyc::Int, expect::String)
    (rn, ra) = split(rst, ":"); act = parse(Int, ra)
    GS.poke!(sim, rn, act); GS.run!(sim, 2); GS.poke!(sim, rn, 1 - act)
    GS.run!(sim, ncyc); GS.eval!(sim)
    v = GS.peek(sim, "out")
    same = all(==(v[1]), v)
    if expect == "-"
        return (ok=same ? 1 : 0, total=1, cycles=ncyc + 2, detail=@sprintf("%d clocks after reset out = 0x%x (no expected value on record)", ncyc, v[1]), value=v[1])
    end
    want = parse(UInt64, expect)
    (ok=(same && v[1] == want) ? 1 : 0, total=1, cycles=ncyc + 2, detail=@sprintf("%d clocks after reset out = 0x%x, expected 0x%x", ncyc, v[1], want), value=v[1])
end

function run_dedicated(io, design, c, kind, expect, reset)
    ref = nothing
    for b in BACKENDS
        lanes = kind == "closed" ? 64 : 256
        sim = GS.Simulator(c; lanes=lanes, backend=b)
        t0 = time()
        r = kind == "closed" ? dedicated_closed(sim, reset, 16000, expect) : kind == "mac" ? dedicated_mac(sim, lanes, 200) : dedicated_gcd(sim, kind, lanes)
        gsync(b)
        sig = GS.signature(sim)
        ref === nothing && (ref = sig)
        st = (r.ok == r.total && sig == ref) ? "pass" : "FAIL"
        emit(io, design, "dedicated", b, lanes, r.cycles, st, r.total, r.total - r.ok, 0, 0, kind == "closed" ? UInt64(r.value) : UInt64(r.ok), UInt64(0), time() - t0,
             r.detail * (sig == ref ? "" : "; final state differs from $(BACKENDS[1])"))
    end
end

# ---- end-state check at scale (run! with the built-in generator; same compiled netlist on both backends)
function run_scale(io, design, p::Plan, lanes_list, ncyc::Int)
    c = p.c
    data = GS.data_inputs(c)
    rs = p.reset === nothing ? nothing : p.ports[p.pport[p.reset[1]]].first
    rs === nothing || (data = filter(!=(rs), data))
    for L in lanes_list
        (GS.ngates(c) + c.nsrc) * cld(L, 64) * 8 > 1.5e9 && continue
        ref = nothing
        for b in BACKENDS
            sim = GS.Simulator(c; lanes=L, backend=b)
            if rs !== nothing
                GS.poke!(sim, rs, p.reset[2]); GS.run!(sim, 2; random=data, seed=11); GS.poke!(sim, rs, 1 - p.reset[2])
            end
            GS.run!(sim, 2; random=data, seed=11); gsync(b)
            t = @elapsed (GS.run!(sim, ncyc; random=data, seed=11); gsync(b))
            sig = GS.signature(sim)
            ref === nothing && (ref = sig)
            ev = ncyc * sim.lanes * GS.ngates(c) / t
            emit(io, design, "scale", b, sim.lanes, ncyc, b == BACKENDS[1] ? "ref" : sig == ref ? "pass" : "FAIL", 0, sig == ref ? 0 : 1, 0, 0, sig, UInt64(0), t,
                 @sprintf("%.3g node evaluations/s; final outputs and state %s", ev, b == BACKENDS[1] ? "(reference)" : sig == ref ? "equal" : "DIFFER"))
            sim = nothing; GC.gc()
            b === :cuda && Main.CUDA.reclaim()
        end
    end
end

# ---- stuck-at fault simulation ------------------------------------------------------------------------
function run_faults(io, design, nl, lib, macros, reset::String; nfaults::Int, cycles::Int, netlist::String="", models::String="", wd::String="", niv::Int=0)
    cf = GS.compile_netlist(nl, lib; macros=macros, faultable=true)
    p = Plan(cf, reset)
    sites = sort!(GS.fault_sites(cf); by=s -> s.name)
    all_faults = Tuple{Int,Int}[(i, v) for i in eachindex(sites) for v in 0:1]
    sel = length(all_faults) <= nfaults ? collect(eachindex(all_faults)) : unique(Int[1 + (k * (length(all_faults) - 1)) ÷ (nfaults - 1) for k in 0:nfaults-1])
    faults = all_faults[sel]
    nf = length(faults)
    L = 64 * cld(nf + 1, 64)
    W = L >> 6
    M = zeros(UInt64, W, length(p.h)); S = similar(M)
    firsts = Vector{Int}[]; masks_ref = Vector{UInt64}[]
    first_ar = zeros(Int, nf)                      # first detection after the reset cycles (reference backend)
    stim1 = Dict{String,Vector{BigInt}}(nm => BigInt[] for (nm, _) in p.ports)
    good = Matrix{UInt64}[]
    for (bi, b) in enumerate(BACKENDS)
        sim = GS.Simulator(cf; lanes=L, backend=b)
        for (j, (si, v)) in enumerate(faults); GS.force!(sim, sites[si], v; lanes=j + 1); end
        tr = GS.watch!(sim, :outputs)
        first = zeros(Int, nf); badc = 0; fb = 0
        t0 = time()
        for k in 1:cycles
            stim_words!(M, p, :same, UInt64(0x5eed), k, L)
            bi == 1 && lane_values!(stim1, p, M, 1)
            write_inputs!(sim, p, M, S)
            GS.step!(sim)
            o = tr.frames[end]; empty!(tr.frames)
            acc = zeros(UInt64, W)
            @inbounds for col in axes(o, 2)
                g = zero(UInt64) - (o[1, col] & 1)
                for w in 1:W; acc[w] |= o[w, col] ⊻ g; end
            end
            for l in GS.lanes_of(acc)
                (2 <= l <= nf + 1 && first[l-1] == 0) && (first[l-1] = k)
                (bi == 1 && k > RESET_CYCLES && 2 <= l <= nf + 1 && first_ar[l-1] == 0) && (first_ar[l-1] = k)
            end
            if bi == 1
                push!(masks_ref, acc)
            elseif acc != masks_ref[k]
                badc += 1; fb == 0 && (fb = k)
            end
        end
        secs = time() - t0
        push!(firsts, first)
        det = count(>(0), first)
        h = UInt64(0)
        for (j, (si, v)) in enumerate(faults); h += mix(fnv(sites[si].name) ⊻ UInt64(v + 1) ⊻ mix(UInt64(first[j]))); end
        st = bi == 1 ? "ref" : (badc == 0 && first == firsts[1]) ? "pass" : "FAIL"
        emit(io, design, "fault", b, L, cycles, st, nf, badc, fb, bi == 1 ? 0 : count(j -> first[j] != firsts[1][j], 1:nf), h, UInt64(det), secs,
             @sprintf("%d of %d stuck-at faults (%d sites, %d faults in all) detected at the outputs in %d cycles (%.1f%%); %.3g fault-cycles/s%s",
                      det, nf, length(sites), length(all_faults), cycles, 100 * det / max(nf, 1), nf * cycles / secs,
                      bi == 1 ? "" : badc == 0 ? "; detection masks equal to $(BACKENDS[1]) in every cycle" : "; detection masks DIFFER"))
        sim = nothing; GC.gc()
        b === :cuda && Main.CUDA.reclaim()
    end
    # independent reference: Icarus Verilog with `force` on a sample of net faults
    niv > 0 || return
    cand = Int[j for (j, (si, _)) in enumerate(faults) if occursin(r"^[A-Za-z_][A-Za-z0-9_$]*$", sites[si].name)]
    isempty(cand) && return
    pick = unique(Int[cand[1+(k*(length(cand)-1))÷max(niv - 1, 1)] for k in 0:min(niv, length(cand))-1])
    t0 = time()
    r = try
        iverilog_fault_first(cf, p, stim1, [(sites[faults[j][1]].name, faults[j][2]) for j in pick], netlist, models, wd, cycles)
    catch e
        emit(io, design, "fault", "iverilog", length(pick), cycles, "skip", 0, 0, 0, 0, UInt64(0), UInt64(0), time() - t0, first(sprint(showerror, e), 200))
        return
    end
    # Icarus Verilog is four-state: before the reset has acted, and when a fault keeps state from being
    # reset, its outputs are x and cannot be compared with a two-state run. Detection is counted after the
    # reset cycles; a fault whose faulty run shows x on an output before either tool detects it is left out.
    (fk, fx) = r
    g = Int[first_ar[j] for j in pick]
    undec = Int[i for i in eachindex(pick) if fk[i] != g[i] && fx[i] > 0 && (g[i] == 0 || fx[i] <= g[i] || fk[i] == 0)]
    cmp = setdiff(eachindex(pick), undec)
    bad = Int[i for i in cmp if fk[i] != g[i]]
    name(i) = "$(sites[faults[pick[i]][1]].name)/sa$(faults[pick[i]][2])"
    emit(io, design, "fault", "iverilog", length(cmp), cycles, isempty(bad) ? "pass" : "FAIL", length(cmp), length(bad), 0, length(undec), UInt64(0), UInt64(count(i -> fk[i] > 0, cmp)), time() - t0,
         (isempty(bad) ? "first detection cycle of $(length(cmp)) forced net faults equal to GateSim ($(count(i -> fk[i] > 0, cmp)) detected)" :
          "$(length(bad)) of $(length(cmp)) faults differ: " * join(("$(name(i)) iverilog $(fk[i]) gatesim $(g[i])" for i in bad), "; ")) *
         (isempty(undec) ? "" : "; $(length(undec)) not comparable (x on the outputs of the faulty run in iverilog)"))
end

# per forced net fault: first cycle after reset in which a known output bit changes (0: never), and the first in which an output is x
function iverilog_fault_first(c, p::Plan, stim, faults, netlist, models, wd, n)
    mkpath(wd)
    pl = GS.port_lists(c)
    wi = max(1, sum(Int[q.second for q in pl.inputs]; init=0)); wo = sum(Int[q.second for q in pl.outputs])
    tb = joinpath(wd, "fault_tb.v")
    open(tb, "w") do io
        println(io, "`timescale 1ns/1ps\nmodule fault_tb;\n  reg ck;\n  reg [", wi - 1, ":0] stim [0:", n - 1, "];\n  reg [", wi - 1, ":0] cur;")
        for (nm, w) in pl.outputs; println(io, "  wire ", w > 1 ? "[$(w-1):0] " : "", "o_", nm, ";"); end
        conns = String[".$(ck)(ck)" for ck in c.clocks]
        off = 0
        for (nm, w) in pl.inputs; push!(conns, ".$(nm)(cur[$(off+w-1):$(off)])"); off += w; end
        for (nm, _) in pl.outputs; push!(conns, ".$(nm)(o_$(nm))"); end
        println(io, "  ", c.top, " dut(", join(conns, ", "), ");\n  integer i, fd, fi;\n  reg [1023:0] of;\n  initial begin")
        println(io, "    if (!\$value\$plusargs(\"fault=%d\", fi)) fi = 0;\n    if (!\$value\$plusargs(\"out=%s\", of)) of = \"out.txt\";")
        println(io, "    \$readmemh(\"stim.hex\", stim);\n    fd = \$fopen(of, \"w\");\n    ck = 0;\n    case (fi)")
        for (k, (net, v)) in enumerate(faults); println(io, "      ", k, ": force dut.", net, " = 1'b", v, ";"); end
        println(io, "      default: ;\n    endcase\n    for (i = 0; i < ", n, "; i = i + 1) begin")
        println(io, "      #1 cur = stim[i];\n      #4 ck = 0;\n      #4 \$fdisplay(fd, \"%b\", {", join(("o_" * q.first for q in reverse(pl.outputs)), ", "), "});")
        println(io, "      #1 ck = 1;\n    end\n    \$fclose(fd);\n    \$finish;\n  end\nendmodule")
    end
    open(joinpath(wd, "stim.hex"), "w") do io
        for k in 1:n
            x = BigInt(0); off = 0
            for (nm, w) in pl.inputs
                x |= (stim[nm][k] & ((BigInt(1) << w) - 1)) << off; off += w
            end
            println(io, string(x; base=16))
        end
    end
    vvp = joinpath(wd, "fault_tb.vvp")
    log = IOBuffer()
    success(pipeline(`iverilog -g2012 -o $vvp -s fault_tb $tb $netlist $models`; stdout=log, stderr=log)) || error("iverilog failed: ", String(take!(log)))
    outs = Vector{Vector{String}}(undef, length(faults) + 1)
    Threads.@threads for k in 0:length(faults)
        of = joinpath(wd, "out_$(k).txt")
        run(pipeline(Cmd(`vvp -n $vvp +fault=$k +out=$of`; dir=wd); stdout=devnull, stderr=devnull))
        outs[k+1] = readlines(of)
    end
    first = zeros(Int, length(faults)); firstx = zeros(Int, length(faults))
    known(ch) = ch == '0' || ch == '1'
    for k in eachindex(faults)
        for cyc in RESET_CYCLES+1:min(n, length(outs[1]), length(outs[k+1]))
            g = outs[1][cyc]; f = outs[k+1][cyc]
            m = min(length(g), length(f))
            (firstx[k] == 0 && any(i -> known(g[i]) && !known(f[i]), 1:m)) && (firstx[k] = cyc)
            if any(i -> known(g[i]) && known(f[i]) && g[i] != f[i], 1:m)
                first[k] = cyc; break
            end
        end
    end
    (first, firstx)
end

# ---- driver ------------------------------------------------------------------------------------------
function main()
    length(ARGS) >= 3 || error("usage: campaign.jl <manifest.tsv> <netlist_dir> <out.tsv> [options]")
    (manifest, ndir, out) = ARGS[1:3]
    tests = Set(split(arg("--tests", "random,directed,dedicated,scale,fault"), ","))
    lanes = parse(Int, arg("--lanes", "256")); cycles = parse(Int, arg("--cycles", "200"))
    nfaults = parse(Int, arg("--faults", "2046")); fcycles = parse(Int, arg("--fault-cycles", "96"))
    scale_lanes = parse.(Int, split(arg("--scale-lanes", "64,4096"), ","))
    maxn = parse(Int, arg("--max-nodes", "100000000")); minn = parse(Int, arg("--min-nodes", "0"))
    only = Regex(arg("--only", "."))
    iv = flag("--iverilog") && GS.iverilog_available()
    ivmax = parse(Int, arg("--iv-max-cells", "60000"))
    rows = [split(l, '\t') for l in readlines(manifest)[2:end] if !isempty(l)]
    sort!(rows; by=r -> parse(Int, r[6]))
    done = Set{String}()
    if flag("--resume") && isfile(out)
        for l in readlines(out)[2:end]; f = split(l, '\t'); f[2] == "done" && push!(done, f[1]); end
    end
    lib = GS.cell_functions(LIB)
    io = open(out, flag("--resume") && isfile(out) ? "a" : "w")
    position(io) == 0 && filesize(out) == 0 && println(io, join(HEADER, '\t'))
    wroot = joinpath(dirname(abspath(out)), "work")
    for r in rows
        (id, file, top, reset, cells, nodes, rams, kind, expect) = String.(r[1:9])
        (occursin(only, id) && minn <= parse(Int, nodes) <= maxn) || continue
        id in done && continue
        println("== ", id, " (", top, ", ", cells, " cells, ", nodes, " nodes)")
        t0 = time()
        try
            path = joinpath(ndir, file)
            nl = GS.read_gate_netlist(path)
            macros = [GS.openram_1rw1r(m) for m in keys(GS.master_counts(nl)) if occursin("sram", m) && !haskey(lib, m)]
            c = GS.compile_netlist(nl, lib; macros=macros)
            p = Plan(c, reset)
            emit(io, id, "compile", "-", 0, 0, "ok", 0, 0, 0, 0, UInt64(0), UInt64(0), time() - t0,
                 "$(length(nl.cells)) cells, $(GS.ngates(c)) nodes, $(GS.nlevels(c)) levels, $(length(c.ff_s)) flops, $(length(c.la_s)) latches, $(length(macros)) RAMs, $(length(p.h)) input bits, $(length(p.outlits)) output bits")
            useiv = iv && isempty(macros) && length(nl.cells) <= ivmax
            models = ""
            wd = joinpath(wroot, id)
            if useiv
                mkpath(wd)
                models = GS.write_cell_models(joinpath(wd, "cells.v"), lib, keys(GS.master_counts(nl)))
                # filler / tap cells of placed netlists (no pins, left out by the reader) need a module for iverilog
                phys = unique(String[m.match for m in eachmatch(r"sky130_fd_sc_hd__(fill|tap|decap)[A-Za-z0-9_]*", read(path, String))])
                open(models, "a") do mio
                    for m in phys; haskey(GS.master_counts(nl), m) || println(mio, "module ", m, "();\nendmodule"); end
                end
            end
            nivl = useiv ? 2 : 0
            if "random" in tests
                res = run_stim(p, :random; lanes=lanes, cycles=cycles, seed=UInt64(0xC0FFEE), keep=useiv, ivlanes=nivl)
                emit_runs(io, id, "random", res, lanes, cycles)
                useiv && iverilog_check(io, id, "random", p, res, path, models, joinpath(wd, "iv_random"), cycles)
            end
            if "directed" in tests
                res = run_stim(p, :directed; lanes=64, cycles=cycles + 56, seed=UInt64(1), keep=useiv, ivlanes=useiv ? 8 : 0)
                emit_runs(io, id, "directed", res, 64, cycles + 56)
                useiv && iverilog_check(io, id, "directed", p, res, path, models, joinpath(wd, "iv_directed"), cycles + 56)
            end
            ("dedicated" in tests && kind != "generic") && run_dedicated(io, id, c, kind, expect, reset)
            "scale" in tests && run_scale(io, id, p, scale_lanes, 20)
            if "fault" in tests
                run_faults(io, id, nl, lib, macros, reset; nfaults=nfaults, cycles=fcycles, netlist=path, models=models, wd=joinpath(wd, "iv_fault"),
                           niv=(useiv && length(nl.cells) <= 25000) ? 16 : 0)
            end
            emit(io, id, "done", "-", 0, 0, "ok", 0, 0, 0, 0, UInt64(0), UInt64(0), time() - t0, "")
        catch e
            e isa InterruptException && rethrow()
            emit(io, id, "done", "-", 0, 0, "error", 0, 0, 0, 0, UInt64(0), UInt64(0), time() - t0, first(sprint(showerror, e), 400))
        end
        GC.gc()
    end
    close(io)
end
main()
