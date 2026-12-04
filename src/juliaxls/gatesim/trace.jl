# Traces (per-cycle samples of chosen signals), comparison against a reference, VCD, switching activity.

"""
    watch!(sim, names=:ports) -> Trace

Record the named signals at every `step!` from now on. `:ports` is every port, `:outputs` the output
ports, `:sources` every input and state element (the record `resimulate` needs).
"""
function watch!(sim::AbstractSim, names=:ports)::Trace
    c = sim.c
    if names === :sources
        t = Trace(["<sources>"], [1:c.nsrc-1], Lit[Lit((i - 1) << 1) for i in 2:c.nsrc], Matrix{UInt64}[])
        push!(sim.traces, t)
        return t
    end
    if names === :ports || names === :outputs
        seen = Set{String}(); list = String[]
        for (bit, _) in vcat(c.inputs, c.outputs)
            b = _split_bit(bit)[1]
            (b in seen) && continue
            push!(seen, b)
            (names === :outputs && c.bus_dir[b] !== :output) && continue
            push!(list, b)
        end
        names = list
    end
    t = Trace(String[], UnitRange{Int}[], Lit[], Matrix{UInt64}[])
    for nm in names
        l = signal_lits(c, nm)
        push!(t.names, String(nm))
        push!(t.ranges, length(t.lits)+1:length(t.lits)+length(l))
        append!(t.lits, l)
    end
    push!(sim.traces, t)
    t
end

"Stop recording `t`."
unwatch!(sim::AbstractSim, t::Trace) = (filter!(x -> x !== t, sim.traces); sim)

"""
    trace_values(t, name; lane=1) -> Vector

Value of `name` in one lane at every recorded cycle (UInt64 up to 64 bits, BigInt above).
"""
function trace_values(t::Trace, name::AbstractString; lane::Integer=1)
    k = findfirst(==(String(name)), t.names)
    k === nothing && error("GateSim: '$(name)' is not in the trace")
    r = t.ranges[k]
    T = length(r) <= 64 ? UInt64 : BigInt
    w = (lane - 1) >> 6 + 1; b = (lane - 1) & 63
    out = Vector{T}(undef, length(t.frames))
    for (i, M) in enumerate(t.frames)
        v = zero(T)
        @inbounds for (j, col) in enumerate(r)
            ((M[w, col] >> b) & 1) == 1 && (v |= one(T) << (j - 1))
        end
        out[i] = v
    end
    out
end

"""
    compare_traces(t, ref; lane=1, from=1, care=nothing) -> Vector{NamedTuple}

Compare a trace with reference values `ref[name][cycle]` (integers). `care[name][cycle]` is an optional
mask of the bits to compare (for 4-state references with unknown bits). Returns the mismatches as
`(cycle, name, got, want)`; empty means equal. Signals missing from `ref` are not compared.
"""
function compare_traces(t::Trace, ref::AbstractDict; lane::Integer=1, from::Integer=1, care=nothing)
    bad = NamedTuple{(:cycle, :name, :got, :want),Tuple{Int,String,BigInt,BigInt}}[]
    for nm in t.names
        haskey(ref, nm) || continue
        got = trace_values(t, nm; lane=lane); want = ref[nm]
        for cyc in from:min(length(got), length(want))
            m = care === nothing || !haskey(care, nm) ? -1 : BigInt(care[nm][cyc])
            (BigInt(got[cyc]) & m) == (BigInt(want[cyc]) & m) || push!(bad, (cycle=cyc, name=nm, got=BigInt(got[cyc]), want=BigInt(want[cyc])))
        end
    end
    bad
end
function compare_traces(a::Trace, b::Trace; lane::Integer=1, from::Integer=1)
    compare_traces(a, Dict{String,Any}(nm => trace_values(b, nm; lane=lane) for nm in b.names); lane=lane, from=from)
end

function _vcd_id(k::Int)::String
    io = IOBuffer()
    while true
        write(io, UInt8(33 + k % 94))
        k = k ÷ 94
        k == 0 && break
        k -= 1
    end
    String(take!(io))
end

"""
    write_vcd(path, t; lane=1, period=10, timescale="1ns", clock="clk", scope="top")

Value-change dump of one lane of a trace. Each recorded cycle is `period` time units; samples are the
settled values of the cycle, written at its start, and a clock with that period is added.
"""
function write_vcd(path::AbstractString, t::Trace; lane::Integer=1, period::Integer=10, timescale::AbstractString="1ns",
                   clock::AbstractString="clk", scope::AbstractString="top")
    vals = [trace_values(t, nm; lane=lane) for nm in t.names]
    open(path, "w") do io
        println(io, "\$date ", "JuliaXLS GateSim", " \$end")
        println(io, "\$version JuliaXLS.GateSim \$end")
        println(io, "\$timescale ", timescale, " \$end")
        println(io, "\$scope module ", scope, " \$end")
        ckid = _vcd_id(0)
        addclk = !isempty(clock) && !(clock in t.names)
        addclk && println(io, "\$var wire 1 ", ckid, " ", clock, " \$end")
        for (k, nm) in enumerate(t.names)
            w = length(t.ranges[k])
            println(io, "\$var wire ", w, " ", _vcd_id(k), " ", replace(nm, ' ' => '_'), w > 1 ? " [$(w-1):0]" : "", " \$end")
        end
        println(io, "\$upscope \$end")
        println(io, "\$enddefinitions \$end")
        emit(k, v) = length(t.ranges[k]) == 1 ? println(io, v == 0 ? '0' : '1', _vcd_id(k)) :
                     println(io, 'b', string(v; base=2), ' ', _vcd_id(k))
        for cyc in 1:length(t.frames)
            println(io, '#', (cyc - 1) * period)
            addclk && println(io, '1', ckid)
            for k in eachindex(t.names)
                (cyc == 1 || vals[k][cyc] != vals[k][cyc-1]) && emit(k, vals[k][cyc])
            end
            if addclk
                println(io, '#', (cyc - 1) * period + period ÷ 2)
                println(io, '0', ckid)
            end
        end
        println(io, '#', length(t.frames) * period)
    end
    path
end

# ---- switching activity ----------------------------------------------------------------------------

_activity_arrays(sim::CpuSim) = (vec(sum(sim.toggles; dims=2)), vec(sum(sim.ones; dims=2)))
function _reset_activity!(sim::CpuSim)
    fill!(sim.toggles, 0); fill!(sim.ones, 0)
    nothing
end

"Restart the activity counters (the next `step!` is the new first sample)."
function reset_activity!(sim::AbstractSim)
    sim.activity || error("GateSim: the simulator was built without activity=true")
    _reset_activity!(sim)
    sim.act_cycles = 0
    sim
end

"""
    activity_report(sim) -> (names, toggles, rate, p1, samples)

Zero-delay switching activity per net since the simulator was built (or `reset_activity!`), summed
over all lanes: `toggles[i]` transitions of net `names[i]` between consecutive cycles, `rate[i]`
transitions per cycle per lane, `p1[i]` the fraction of samples at 1. Constant nets are left out.
"""
function activity_report(sim::AbstractSim)
    sim.activity || error("GateSim: the simulator was built without activity=true")
    c = sim.c
    (tg, on) = _activity_arrays(sim)
    samples = sim.act_cycles * sim.lanes
    trans = max(sim.act_cycles - 1, 1) * sim.lanes
    names = String[]; toggles = UInt64[]; rate = Float64[]; p1 = Float64[]
    for id in 3:length(c.netnames)
        l = c.net_lit[id]
        i = lit_index(l)
        i == 1 && continue
        push!(names, c.netnames[id]); push!(toggles, tg[i]); push!(rate, tg[i] / trans)
        o = Int(on[i])
        push!(p1, (lit_inv(l) ? samples - o : o) / max(samples, 1))
    end
    (names=names, toggles=toggles, rate=rate, p1=p1, samples=samples)
end

"""
    write_saif(path, sim; period_ps=10_000, toggles=nothing)

Backward SAIF of the net activity. Durations are summed over the lanes (`DURATION` is cycles x lanes x
period), so `TC / DURATION` is the average toggle rate. `toggles` (per node, e.g. `DelayResult.toggles`)
replaces the zero-delay counts with glitch-accurate ones.
"""
function write_saif(path::AbstractString, sim::AbstractSim; period_ps::Integer=10_000, toggles=nothing)
    sim.activity || error("GateSim: the simulator was built without activity=true")
    c = sim.c
    (tg, on) = _activity_arrays(sim)
    samples = sim.act_cycles * sim.lanes
    open(path, "w") do io
        println(io, "(SAIFILE\n(SAIFVERSION \"2.0\")\n(DIRECTION \"backward\")\n(DESIGN \"", c.top, "\")")
        println(io, "(VENDOR \"JuliaXLS\")\n(PROGRAM_NAME \"GateSim\")\n(VERSION \"1.0\")\n(DIVIDER / )\n(TIMESCALE 1 ps)")
        println(io, "(DURATION ", samples * period_ps, ")\n(INSTANCE ", c.top, "\n  (NET")
        for id in 3:length(c.netnames)
            l = c.net_lit[id]
            i = lit_index(l)
            i == 1 && continue
            o = Int(on[i]); lit_inv(l) && (o = samples - o)
            tc = toggles === nothing ? tg[i] : toggles[i]
            nm = replace(replace(c.netnames[id], "[" => "\\["), "]" => "\\]")
            println(io, "    (", nm, " (T0 ", (samples - o) * period_ps, ") (T1 ", o * period_ps, ") (TX 0) (TC ", Int(tc), ") (IG 0))")
        end
        println(io, "  )\n)\n)")
    end
    path
end
