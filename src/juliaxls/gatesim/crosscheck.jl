# Cross-checks against an event-driven simulator (Icarus Verilog) and the RTL simulator of the front end.
# The testbench mirrors `step!`: inputs change just after the rising edge, outputs are sampled just
# before the next one.

iverilog_available() = HDLSim.hdl_sim_available()      # the selected simulator (JXLS_SIM: iverilog / xezim)

"Ports of a compiled netlist as (name, width) in header order; clocks are left out of `inputs`."
function port_lists(c::CompiledNetlist)
    ins = Pair{String,Int}[]; outs = Pair{String,Int}[]
    seen = Set{String}()
    for (bit, _) in vcat(c.inputs, c.outputs)
        b = _split_bit(bit)[1]
        (b in seen) && continue
        push!(seen, b)
        w = length(c.buses[b])
        c.bus_dir[b] === :output ? push!(outs, b => w) : (b in c.clocks) || push!(ins, b => w)
    end
    (inputs=ins, outputs=outs)
end

"""
    random_stimulus(inputs, ncycles; seed=1, reset=nothing, reset_cycles=2, reset_again=0.0)
        -> Dict{String,Vector{BigInt}}

Random values per input and cycle. `reset = "rst_n" => 0` holds that input at the active value for
the first `reset_cycles` cycles and inactive afterwards, except with probability `reset_again` per cycle.
"""
function random_stimulus(inputs::Vector{Pair{String,Int}}, ncycles::Int; seed::Integer=1, reset=nothing,
                         reset_cycles::Int=2, reset_again::Float64=0.0)
    s = UInt64(seed)
    nxt() = (s = _mix64(s); s)
    stim = Dict{String,Vector{BigInt}}()
    for (nm, w) in inputs
        v = Vector{BigInt}(undef, ncycles)
        for k in 1:ncycles
            x = BigInt(0)
            for j in 0:(w-1)÷64
                x |= BigInt(nxt()) << (64j)
            end
            v[k] = x & ((BigInt(1) << w) - 1)
        end
        stim[nm] = v
    end
    if reset !== nothing
        (rn, active) = reset
        for k in 1:ncycles
            on = k <= reset_cycles || (nxt() / typemax(UInt64) < reset_again)
            stim[rn][k] = on ? BigInt(active) : BigInt(1 - active)
        end
    end
    stim
end

"""
    iverilog_trace(sources, top, inputs, outputs, clocks, stims; workdir, defines=String[])
        -> Vector{(values, care)}

Simulate `top` in Icarus Verilog once per stimulus in `stims` (each a `Dict name => per-cycle values`).
Returns per stimulus the output values per cycle and the mask of bits that were 0 / 1 (not x / z).
"""
function iverilog_trace(sources::Vector{String}, top::AbstractString, inputs::Vector{Pair{String,Int}},
                        outputs::Vector{Pair{String,Int}}, clocks::Vector{String}, stims::Vector;
                        workdir::AbstractString, defines::Vector{String}=String[])
    mkpath(workdir)
    n = length(first(values(first(stims))))
    wi = max(1, sum(Int[p.second for p in inputs]; init=0)); wo = sum(Int[p.second for p in outputs])
    tb = joinpath(workdir, "gatesim_tb.v")
    open(tb, "w") do io
        println(io, "`timescale 1ns/1ps\nmodule gatesim_tb;")
        println(io, "  reg ck;\n  reg [", wi - 1, ":0] stim [0:", n - 1, "];\n  reg [", wi - 1, ":0] cur;")
        for (nm, w) in outputs
            println(io, "  wire ", w > 1 ? "[$(w-1):0] " : "", "o_", nm, ";")
        end
        conns = String[]
        for ck in clocks; push!(conns, ".$(ck)(ck)"); end
        off = 0
        for (nm, w) in inputs
            push!(conns, ".$(nm)(cur[$(off+w-1):$(off)])")
            off += w
        end
        for (nm, _) in outputs; push!(conns, ".$(nm)(o_$(nm))"); end
        println(io, "  ", top, " dut(", join(conns, ", "), ");")
        println(io, "  integer i, fd;\n  reg [1023:0] sf, of;\n  initial begin")
        println(io, "    if (!\$value\$plusargs(\"stim=%s\", sf)) sf = \"stim.hex\";")
        println(io, "    if (!\$value\$plusargs(\"out=%s\", of)) of = \"out.txt\";")
        println(io, "    \$readmemh(sf, stim);\n    fd = \$fopen(of, \"w\");\n    ck = 0;")
        println(io, "    for (i = 0; i < ", n, "; i = i + 1) begin")
        # inputs 1 ns after the rising edge (never in the same time step), falling edge at 5, sample at 9
        println(io, "      #1 cur = stim[i];\n      #4 ck = 0;\n      #4 \$fdisplay(fd, \"%b\", {", join(("o_" * p.first for p in reverse(outputs)), ", "), "});")
        println(io, "      #1 ck = 1;\n    end\n    \$fclose(fd);\n    \$finish;\n  end\nendmodule")
    end
    img = HDLSim.compile_sim(vcat([tb], sources); top="gatesim_tb", dir=workdir, name="gatesim_tb", defines)
    results = Tuple{Dict{String,Vector{BigInt}},Dict{String,Vector{BigInt}}}[]
    for (si, stim) in enumerate(stims)
        sf = joinpath(workdir, "stim_$(si).hex"); of = joinpath(workdir, "out_$(si).txt")
        open(sf, "w") do io
            for k in 1:n
                x = BigInt(0); off = 0
                for (nm, w) in inputs
                    x |= (BigInt(stim[nm][k]) & ((BigInt(1) << w) - 1)) << off
                    off += w
                end
                println(io, string(x; base=16))
            end
        end
        ok, out = HDLSim.run_sim(img; plusargs=["stim=$sf", "out=$of"], dir=workdir, max_time="1000s")
        ok || error("GateSim: $(img.sim) run failed:\n", last(out, 2000))
        vals = Dict{String,Vector{BigInt}}(p.first => BigInt[] for p in outputs)
        care = Dict{String,Vector{BigInt}}(p.first => BigInt[] for p in outputs)
        for line in eachline(of)
            length(line) == wo || continue
            off = 0                                  # from the least significant character
            for (nm, w) in outputs
                v = BigInt(0); m = BigInt(0)
                for j in 0:w-1
                    ch = line[wo-off-j]
                    if ch == '1'
                        v |= BigInt(1) << j; m |= BigInt(1) << j
                    elseif ch == '0'
                        m |= BigInt(1) << j
                    end
                end
                push!(vals[nm], v); push!(care[nm], m)
                off += w
            end
        end
        push!(results, (vals, care))
    end
    results
end

"""
    rsim_trace(m, inputs, outputs, clocks, stim; lowered=nothing) -> (values, care)

The same stimulus protocol on the RTL simulator `VerilogFrontend.RSim` (module `m` is an `ElabModule`).
"""
function rsim_trace(m, inputs::Vector{Pair{String,Int}}, outputs::Vector{Pair{String,Int}}, clocks::Vector{String},
                    stim::AbstractDict; lowered=nothing)
    s = VF.RSim(m; lowered=lowered)
    n = length(first(values(stim)))
    vals = Dict{String,Vector{BigInt}}(p.first => BigInt[] for p in outputs)
    care = Dict{String,Vector{BigInt}}(p.first => BigInt[] for p in outputs)
    for ck in clocks; VF.poke!(s, ck, 0); end
    for k in 1:n
        for (nm, _) in inputs; VF.poke!(s, nm, stim[nm][k]); end
        for ck in clocks; VF.poke!(s, ck, 0); end
        for (nm, w) in outputs
            cv = VF.peekc(s, nm)
            push!(vals[nm], cv.val & ~cv.xz); push!(care[nm], ((BigInt(1) << w) - 1) & ~cv.xz)
        end
        for ck in clocks; VF.poke!(s, ck, 1); end
    end
    (vals, care)
end

"""
    gatesim_trace(c, stims; lanes=64, backend=:cpu, kwargs...) -> (sim, trace)

Run the stimuli (one per lane, lanes beyond `length(stims)` repeat the last one) and record all ports.
"""
function gatesim_trace(c::CompiledNetlist, stims::Vector; backend::Symbol=:cpu, kwargs...)
    sim = Simulator(c; lanes=length(stims), backend=backend, kwargs...)
    t = watch!(sim, :ports)
    pl = port_lists(c)
    n = length(first(values(first(stims))))
    for k in 1:n
        for (nm, _) in pl.inputs
            poke!(sim, nm, BigInt[stims[min(l, length(stims))][nm][k] for l in 1:sim.lanes])
        end
        step!(sim)
    end
    (sim, t)
end

"""
    crosscheck(c, stims, refs; from=1) -> (mismatches, compared_bits, unknown_bits)

Compare a GateSim run of `stims` with reference results `refs[lane] = (values, care)` as returned by
`iverilog_trace` / `rsim_trace`. Unknown reference bits are skipped and counted.
"""
function crosscheck(c::CompiledNetlist, stims::Vector, refs::Vector; from::Integer=1, kwargs...)
    (sim, t) = gatesim_trace(c, stims; kwargs...)
    bad = Any[]; nb = 0; nx = 0
    pl = port_lists(c)
    for (lane, (vals, care)) in enumerate(refs)
        for m in compare_traces(t, vals; lane=lane, from=from, care=care)
            push!(bad, (lane=lane, cycle=m.cycle, name=m.name, got=m.got, want=m.want))
        end
        for (nm, w) in pl.outputs, k in from:length(care[nm])
            cb = count_ones(care[nm][k]); nb += cb; nx += w - cb
        end
    end
    (mismatches=bad, compared_bits=nb, unknown_bits=nx)
end

yosys_available() = Sys.which("yosys") !== nothing

"""
    yosys_synth(rtl_files, top, liberty, out_netlist; sv=false) -> out_netlist

Map RTL to the cells of `liberty` with Yosys / ABC and write a flat structural netlist (the same recipe
as `PhysicalImplementation.synthesize_block`, without a TechSpec).
"""
function yosys_synth(rtl_files, top::AbstractString, liberty::AbstractString, out::AbstractString; sv::Bool=false)
    mkpath(dirname(abspath(out)))
    ys = out * ".ys"
    lib = abspath(liberty)
    open(ys, "w") do io
        for f in (rtl_files isa AbstractString ? (rtl_files,) : rtl_files)
            println(io, "read_verilog ", sv ? "-sv " : "", abspath(f))
        end
        println(io, "synth -top ", top, " -flatten")
        println(io, "dfflibmap -liberty ", lib)
        println(io, "abc -liberty ", lib)
        println(io, "opt_clean -purge")
        println(io, "write_verilog -noattr -noexpr -nohex -nodec ", abspath(out))
    end
    log = IOBuffer()
    ok = success(pipeline(`yosys -q -s $ys`; stdout=log, stderr=log))
    (ok && isfile(out)) || error("GateSim: yosys failed:\n", String(take!(log)))
    out
end

_vid(name::AbstractString) = occursin(r"^[A-Za-z_][A-Za-z0-9_$]*$", name) ? String(name) : string("\\", name, " ")

"""
    iverilog_toggles(netlist, top, c, lib, dm, stim; period_ps, workdir, from=2) -> Dict{String,Int}

Event-driven reference for `resimulate`: simulate the netlist in Icarus Verilog with the delays of `dm`
annotated per instance (inertial on gate outputs), inputs changing 1 ps after the rising edge
(`with_input_delay(c, dm, 1)` gives `resimulate` the same), and count the 0 <-> 1 transitions of every
net in cycles `from:end`. Rising-edge flip-flop designs; delays are rounded to whole picoseconds.
"""
function iverilog_toggles(netlist::AbstractString, top::AbstractString, c::CompiledNetlist, lib::Dict{String,CellFn},
                          dm::DelayModel, stim::AbstractDict; period_ps::Integer, workdir::AbstractString, from::Integer=2)
    mkpath(workdir)
    pl = port_lists(c)
    n = length(first(values(stim)))
    masters = unique(c.cell_master)
    models = write_cell_models(joinpath(workdir, "cells_timed.v"), lib, masters; timed=true)
    names = Vector{String}(undef, length(c.cell_index))
    for (k, v) in c.cell_index; names[v] = k; end
    wi = max(1, sum(Int[p.second for p in pl.inputs]; init=0))
    tb = joinpath(workdir, "gatesim_timed_tb.v")
    vcd = joinpath(workdir, "timed.vcd")
    open(tb, "w") do io
        println(io, "`timescale 1ps/1ps\nmodule gatesim_timed_tb;")
        println(io, "  reg ck;\n  reg [", wi - 1, ":0] stim [0:", n - 1, "];\n  reg [", wi - 1, ":0] cur;")
        conns = String[".$(ck)(ck)" for ck in c.clocks]
        off = 0
        for (nm, w) in pl.inputs
            push!(conns, ".$(nm)(cur[$(off+w-1):$(off)])"); off += w
        end
        println(io, "  ", top, " dut(", join(conns, ", "), ");")
        seq = _seq_cells(c)
        for k in eachindex(c.drv_net)
            net = c.drv_net[k]; ci = c.drv_cell[k]
            net <= 2 && continue
            f = get(lib, c.cell_master[ci], nothing)
            f === nothing && continue
            oi = findfirst(==(c.drv_pin[k]), f.outputs)
            i = lit_index(c.net_lit[net])
            (ci in seq) && (i > c.nsrc) && continue
            d = round(Int, dm.delay[i])
            d > 0 && println(io, "  defparam dut.", _vid(names[ci]), ".D", (ci in seq) ? 0 : oi - 1, " = ", d, ";")
        end
        println(io, "  integer i;\n  initial begin\n    \$readmemh(\"", joinpath(workdir, "timed_stim.hex"), "\", stim);")
        println(io, "    \$dumpfile(\"", vcd, "\");\n    \$dumpvars(1, dut);\n    ck = 0;")
        println(io, "    for (i = 0; i < ", n, "; i = i + 1) begin")
        println(io, "      #1 cur = stim[i];\n      #", period_ps ÷ 2 - 1, " ck = 0;\n      #", period_ps - period_ps ÷ 2, " ck = 1;\n    end")
        println(io, "    \$finish;\n  end\nendmodule")
    end
    open(joinpath(workdir, "timed_stim.hex"), "w") do io
        for k in 1:n
            x = BigInt(0); off = 0
            for (nm, w) in pl.inputs
                x |= (BigInt(stim[nm][k]) & ((BigInt(1) << w) - 1)) << off; off += w
            end
            println(io, string(x; base=16))
        end
    end
    img = HDLSim.compile_sim([tb, abspath(netlist), models]; top="gatesim_timed_tb", dir=workdir, name="gatesim_timed_tb", wave=true)
    ok, out = HDLSim.run_sim(img; dir=workdir, max_time="1000s")
    ok || error("GateSim: $(img.sim) run failed:\n", last(out, 2000))
    vcd_toggles(vcd; t0=(from - 1) * period_ps, t1=n * period_ps)
end

"""
    vcd_toggles(path; t0=0, t1=typemax(Int)) -> Dict{String,Int}

0 <-> 1 transitions per signal bit (`name` or `name[k]`) of a VCD file at times `t0 <= t < t1`.
"""
function vcd_toggles(path::AbstractString; t0::Integer=0, t1::Integer=typemax(Int))
    ids = Dict{String,Vector{Tuple{String,Int,Int}}}()          # id => (name, msb, lsb)
    last = Dict{String,String}()
    cnt = Dict{String,Int}()
    t = 0
    bitname(nm, msb, lsb, j, w) = w == 1 && msb < 0 ? nm : string(nm, "[", msb >= lsb ? msb - j : msb + j, "]")
    function change(id, val)
        haskey(ids, id) || return
        old = get(last, id, "")
        last[id] = val
        (t0 <= t < t1 && !isempty(old)) || return
        for (nm, msb, lsb) in ids[id]
            w = length(val)
            for j in 0:w-1
                a = old[j+1]; b = val[j+1]
                if (a == '0' && b == '1') || (a == '1' && b == '0')
                    k = bitname(nm, msb, lsb, j, w)
                    cnt[k] = get(cnt, k, 0) + 1
                end
            end
        end
    end
    widths = Dict{String,Int}()
    for line in eachline(path)
        isempty(line) && continue
        ch = line[1]
        if ch == '$'
            m = match(r"^\$var\s+\w+\s+(\d+)\s+(\S+)\s+(\S+)(?:\s+\[(\d+)(?::(\d+))?\])?\s+\$end", line)
            m === nothing && continue
            w = parse(Int, m[1])
            msb = m[4] === nothing ? -1 : parse(Int, m[4])
            lsb = m[5] === nothing ? msb : parse(Int, m[5])
            push!(get!(() -> Tuple{String,Int,Int}[], ids, String(m[2])), (String(m[3]), msb, lsb))
            widths[String(m[2])] = w
        elseif ch == '#'
            t = parse(Int, SubString(line, 2))
        elseif ch == 'b' || ch == 'B'
            parts = split(line)
            length(parts) == 2 || continue
            id = String(parts[2]); w = get(widths, id, 0)
            v = lowercase(String(parts[1][2:end]))
            length(v) < w && (v = repeat(v[1] == '1' ? "0" : string(v[1]), w - length(v)) * v)
            change(id, v)
        elseif ch == '0' || ch == '1' || ch == 'x' || ch == 'z' || ch == 'X' || ch == 'Z'
            change(String(SubString(line, 2)), string(lowercase(ch)))
        end
    end
    for v in values(ids), (nm, msb, lsb) in v                  # signals without a transition: count 0
        w = msb < 0 ? 1 : abs(msb - lsb) + 1
        for j in 0:w-1
            get!(cnt, bitname(nm, msb, lsb, j, w), 0)
        end
    end
    cnt
end

"""
    compare_toggles(c, counts, ref) -> (nets, equal, total, total_ref, worst)

Compare per-node toggle counts (`DelayResult.toggles`) with reference counts by net name (`iverilog_toggles`).
"""
function compare_toggles(c::CompiledNetlist, counts::AbstractVector, ref::AbstractDict)
    nets = 0; eq = 0; tot = 0; totref = 0
    worst = Tuple{String,Int,Int}[]
    seen = Set{Int}()
    for (nm, id) in c.netid
        id > 2 || continue
        i = lit_index(c.net_lit[id])
        (i > 1 && !(i in seen) && haskey(ref, nm)) || continue     # nets the reference dump does not have are skipped
        (i in c.clock_idx) && continue
        push!(seen, i)
        a = Int(counts[i]); b = ref[nm]
        nets += 1; tot += a; totref += b
        a == b ? (eq += 1) : push!(worst, (nm, a, b))
    end
    sort!(worst; by=x -> -abs(x[2] - x[3]))
    (nets=nets, equal=eq, total=tot, total_ref=totref, worst=worst[1:min(10, end)])
end
