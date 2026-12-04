# Delay-annotated re-simulation (the second phase of GL0AM): the zero-delay run records the inputs and
# state elements of every cycle; each cycle is then an independent problem (the settled values of the
# previous cycle, the source changes at the clock edge) and is re-simulated with gate delays to get
# the transitions inside the cycle, glitches included. Cycles and lanes run in parallel on threads.
#
# A node's waveform within a cycle is its initial value plus a sorted list of toggle times.
# Delays sit on the node that drives a net (one delay per cell output: transport delay with inertial
# filtering, i.e. a new input event that arrives before a pending output event matures cancels it);
# nodes inside a cell have zero delay.

"Delay in picoseconds per node (0 for nodes inside a cell)."
struct DelayModel
    delay::Vector{Float32}
    desc::String
end

function _delay_check(c::CompiledNetlist)
    c.own_nets || error("GateSim: delay simulation needs compile_netlist(...; own_nets=true)")
end

_seq_cells(c::CompiledNetlist) = Set{Int32}(c.cell_index[n] for n in vcat(c.ff_name, c.la_name))

"A copy of `dm` in which the primary inputs change `ps` after the clock edge."
function with_input_delay(c::CompiledNetlist, dm::DelayModel, ps::Real)
    d = copy(dm.delay)
    for (_, l) in c.inputs
        i = lit_index(l)
        1 < i <= c.nsrc && (d[i] = Float32(ps))
    end
    DelayModel(d, dm.desc)
end

"""
    unit_delays(c; ps=100, clk_to_q=ps) -> DelayModel

The same delay on every cell output, `clk_to_q` on every state element.
"""
function unit_delays(c::CompiledNetlist; ps::Real=100, clk_to_q::Real=ps)
    _delay_check(c)
    d = zeros(Float32, c.nnodes)
    seq = _seq_cells(c)
    for (k, net) in enumerate(c.drv_net)
        net <= 2 && continue
        i = lit_index(c.net_lit[net])
        i > 1 || continue
        # a sequential cell: the delay is on its state element, its other outputs follow without delay
        d[i] = i <= c.nsrc ? Float32(clk_to_q) : (c.drv_cell[k] in seq) ? 0.0f0 : Float32(ps)
    end
    DelayModel(d, "unit $(ps) ps")
end

"""
    liberty_delays(c, nl, db; net_cap_ff=Dict(), round_ps=false) -> DelayModel

Cell delays from the Liberty timing view (`PhysicalImplementation.load_liberty_timing`): for every
cell output the slowest arc, intrinsic delay plus drive resistance times load. The load is the sum
of the sink pin capacitances plus the wire capacitance in `net_cap_ff` (by net name, e.g. from a SPEF
file: `spef_net_caps(path)`).
"""
function liberty_delays(c::CompiledNetlist, nl::GNetlist, db; net_cap_ff::AbstractDict=Dict{String,Float64}(), round_ps::Bool=false)
    _delay_check(c)
    load = zeros(Float64, length(c.netnames))
    isout = Set{Tuple{Int32,String}}(zip(c.drv_cell, c.drv_pin))
    for (ci, cell) in enumerate(nl.cells)
        ct = get(db.cells, cell.master, nothing)
        for (pin, net) in cell.pins
            ((Int32(ci), pin) in isout) && continue
            pi = ct === nothing ? nothing : get(ct.pins, pin, nothing)
            load[net] += pi === nothing ? db.default_pin_cap_ff : pi.cap_ff
        end
    end
    if !isempty(net_cap_ff)
        for (nm, cap) in net_cap_ff
            id = get(c.netid, nm, Int32(0))
            id == 0 && (id = get(c.netid, replace(nm, "/" => "."), Int32(0)))
            id > 2 && (load[id] += cap)
        end
    end
    d = zeros(Float32, c.nnodes)
    seq = _seq_cells(c)
    for k in eachindex(c.drv_net)
        net = c.drv_net[k]
        net <= 2 && continue
        i = lit_index(c.net_lit[net])
        i > 1 || continue
        ct = get(db.cells, c.cell_master[c.drv_cell[k]], nothing)
        best = -1.0
        if ct !== nothing
            for a in ct.arcs
                a.to_pin == c.drv_pin[k] || continue
                best = max(best, a.d_int_ps + a.r_drv_ohm * load[net] / 1000)
            end
        end
        best < 0 && (best = db.default_d_int_ps + db.default_r_drv_ohm * load[net] / 1000)
        round_ps && (best = max(1.0, round(best)))
        (i > c.nsrc && c.drv_cell[k] in seq) && continue      # second output of a sequential cell
        d[i] = max(d[i], Float32(best))
    end
    DelayModel(d, "liberty")
end

"""
Result of `resimulate`. `toggles[i]` counts every transition of node `i` (glitches included),
`functional[i]` the cycles in which its settled value changed; `toggles - functional` is glitch
activity. `net_toggles(c, r)` gives the counts by net name.
"""
struct DelayResult
    toggles::Vector{UInt64}
    functional::Vector{UInt64}
    samples::Int                    # (cycle, lane) pairs simulated
    latest_ps::Float64              # latest transition seen in any sample
    late::Int                       # samples with a transition after `period_ps`
    inconsistent::Int               # nodes whose final value disagrees with the zero-delay value (must be 0)
end

mutable struct _Resim
    init::Vector{Bool}
    fin::Vector{Bool}
    ptr::Vector{Int32}
    times::Vector{Float32}
    tog::Vector{UInt64}
    fn::Vector{UInt64}
    latest::Float32
    late::Int
    bad::Int
end
_Resim(n::Int) = _Resim(fill(false, n), fill(false, n), zeros(Int32, n + 1), Float32[], zeros(UInt64, n), zeros(UInt64, n), 0.0f0, 0, 0)

@inline _fbit(M::Matrix{UInt64}, w::Int, b::Int, col::Int) = @inbounds ((M[w, col] >> b) & 1) == 1

function _resim_sample!(st::_Resim, c::CompiledNetlist, delay::Vector{Float32}, A::Matrix{UInt64}, B::Matrix{UInt64},
                        lane::Int, period::Float32)
    w = (lane - 1) >> 6 + 1; b = (lane - 1) & 63
    init = st.init; fin = st.fin; ptr = st.ptr; times = st.times
    fa = c.fa; fb = c.fb; isx = c.isxor
    empty!(times)
    @inbounds begin
        init[1] = false; fin[1] = false
        ptr[1] = 1
        for i in 2:c.nsrc
            x = _fbit(A, w, b, i - 1); y = _fbit(B, w, b, i - 1)
            init[i] = x; fin[i] = y
            ptr[i] = length(times) + 1
            if x != y
                push!(times, delay[i])
                st.tog[i] += 1; st.fn[i] += 1
            end
        end
        latest = 0.0f0
        for n in c.nsrc+1:c.nnodes
            a = fa[n]; bb = fb[n]
            ia = (a >> 1) % Int + 1; ib = (bb >> 1) % Int + 1
            na = (a & LIT1) == LIT1; nb = (bb & LIT1) == LIT1
            x = isx[n]
            va = init[ia] ⊻ na; vb = init[ib] ⊻ nb
            o = x ? (va ⊻ vb) : (va & vb)
            init[n] = o
            ptr[n] = length(times) + 1                  # also closes the event list of node n - 1
            pa = Int(ptr[ia]); ea = Int(ptr[ia+1]) - 1
            pb = Int(ptr[ib]); eb = Int(ptr[ib+1]) - 1
            if pa <= ea || pb <= eb
                d = delay[n]
                base = length(times)
                while pa <= ea || pb <= eb
                    ta = pa <= ea ? times[pa] : Inf32
                    tb = pb <= eb ? times[pb] : Inf32
                    t = min(ta, tb)
                    if ta == t; va = !va; pa += 1; end
                    if tb == t; vb = !vb; pb += 1; end
                    no = x ? (va ⊻ vb) : (va & vb)
                    if no != o
                        o = no
                        if length(times) > base && t < times[end]
                            pop!(times)                 # the pending output event is cancelled
                        else
                            push!(times, t + d)
                        end
                    end
                end
                cnt = length(times) - base
                if cnt > 0
                    st.tog[n] += cnt % UInt64
                    latest = max(latest, times[end])
                end
            end
            fo = x ? ((fin[ia] ⊻ na) ⊻ (fin[ib] ⊻ nb)) : ((fin[ia] ⊻ na) & (fin[ib] ⊻ nb))
            fin[n] = fo
            fo != init[n] && (st.fn[n] += 1)
            o == fo || (st.bad += 1)
        end
        ptr[c.nnodes+1] = length(times) + 1
        st.latest = max(st.latest, latest)
        latest > period && (st.late += 1)
    end
    nothing
end

"""
    resimulate(c, sources, dm; lanes=1:1, cycles=2:ncycles(sources), period_ps=Inf) -> DelayResult

Re-simulate recorded cycles with delays. `sources` is the trace `watch!(sim, :sources)` of a zero-delay
run. Cycle `k` starts from the settled values of cycle `k-1`; inputs change at time 0 and state
elements after their clock-to-output delay. Single rising-edge clock designs without latches only.
"""
function resimulate(c::CompiledNetlist, sources::Trace, dm::DelayModel; lanes=1:1, cycles=2:ncycles(sources),
                    period_ps::Real=Inf, threads::Int=Threads.nthreads())::DelayResult
    _delay_check(c)
    (c.two_phase || !isempty(c.la_s) || any(g -> g.negedge, c.groups)) &&
        error("GateSim: resimulate supports single rising-edge clock designs without latches")
    length(sources.lits) == c.nsrc - 1 || error("GateSim: resimulate needs the trace of watch!(sim, :sources)")
    length(dm.delay) == c.nnodes || error("GateSim: the delay model belongs to another netlist")
    jobs = Tuple{Int,Int}[(k, l) for k in cycles for l in lanes if 2 <= k <= ncycles(sources)]
    nt = clamp(threads, 1, max(1, min(Threads.nthreads(), length(jobs))))
    states = [_Resim(c.nnodes) for _ in 1:nt]
    per = Float32(period_ps)
    Threads.@threads :static for t in 1:nt
        st = states[t]
        for j in (t-1)*length(jobs)÷nt+1:t*length(jobs)÷nt
            (k, l) = jobs[j]
            _resim_sample!(st, c, dm.delay, sources.frames[k-1], sources.frames[k], l, per)
        end
    end
    tog = zeros(UInt64, c.nnodes); fn = zeros(UInt64, c.nnodes)
    for st in states
        tog .+= st.tog; fn .+= st.fn
    end
    DelayResult(tog, fn, length(jobs), Float64(maximum(s.latest for s in states)), sum(s.late for s in states),
                sum(s.bad for s in states))
end

"Toggle counts of a `DelayResult` (or any per-node count vector) by net name."
function net_toggles(c::CompiledNetlist, counts::AbstractVector)::Dict{String,Int}
    out = Dict{String,Int}()
    for id in 3:length(c.netnames)
        i = lit_index(c.net_lit[id])
        i > 1 && (out[c.netnames[id]] = Int(counts[i]))
    end
    out
end
net_toggles(c::CompiledNetlist, r::DelayResult) = net_toggles(c, r.toggles)
