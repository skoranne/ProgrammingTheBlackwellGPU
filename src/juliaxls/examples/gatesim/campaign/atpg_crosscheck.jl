#!/usr/bin/env julia
# Full-scan stuck-at fault simulation, two independent implementations on the same fault list and the same
# patterns: JuliaXLS.ATPG (PPSFP fault simulator, its own Liberty and netlist readers) and JuliaXLS.GateSim
# (one fault per lane through `force!`, lane 1 fault-free). For every fault the index of the first
# detecting pattern must be the same.
#
#   julia -t auto --project=. examples/gatesim/campaign/atpg_crosscheck.jl <out.tsv> <netlist.v>[,reset:active] ...
#         [--patterns 256] [--max-faults 32766]
#
# A pattern sets the primary inputs and every flip-flop (scan load); observed are the primary outputs and
# the next-state input of every flip-flop (capture). The reset input is held inactive: the two tools model
# an active asynchronous reset during capture differently (ATPG forces the captured value, GateSim does not).
using JuliaXLS
using Printf
const GS = JuliaXLS.GateSim
const AT = JuliaXLS.ATPG

const LIB = get(ENV, "GATESIM_LIBERTY", joinpath(@__DIR__, "..", "..", "..", "tech", "sky130", "sky130_fd_sc_hd__tt_025C_1v80.lib"))
const mix = GS._mix64
fnv(s::AbstractString) = foldl((h, b) -> (h ⊻ UInt64(b)) * 0x00000100000001b3, codeunits(s); init=0xcbf29ce484222325)
arg(name, default) = (i = findfirst(==(name), ARGS); i === nothing ? default : ARGS[i+1])

function crosscheck(io, path::String, reset::String, npat::Int, maxf::Int, liba, libg)
    ca = AT.load_circuit(path, liba)
    fl = AT.build_faults(ca)
    names = vcat(ca.pi_names, String[ca.nl.insts[i].name for i in ca.flops])
    (rn, ra) = reset == "-" ? ("", 0) : (String(split(reset, ":")[1]), parse(Int, split(reset, ":")[2]))
    inputs = BitVector[BitVector(n == rn ? ra == 0 : (mix(fnv(n) ⊻ mix(UInt64(k))) & 1) == 1 for n in names) for k in 1:npat]
    ids = Int32[i for i in 1:length(fl) if fl.faults[i].kind == AT.FK_NET || fl.faults[i].kind == AT.FK_PIN]
    total = length(ids)
    length(ids) > maxf && (ids = ids[unique(Int[1 + (k * (length(ids) - 1)) ÷ (maxf - 1) for k in 0:maxf-1])])
    ta = @elapsed ((first_a, _) = AT.fault_grade(fl, inputs; ids=ids))

    nl = GS.read_gate_netlist(path)
    cf = GS.compile_netlist(nl, libg; faultable=true)
    sites = Vector{Union{Nothing,GS.FaultSite}}(undef, length(ids))
    for (k, i) in enumerate(ids)
        f = fl.faults[i]
        sites[k] = try
            f.inst == 0 ? GS.fault_site(cf, fl.names[f.pin]) : GS.fault_site(cf, ca.nl.insts[f.inst].name, fl.names[f.pin])
        catch
            nothing
        end
    end
    mapped = Int[k for k in eachindex(ids) if sites[k] !== nothing]
    L = 64 * cld(length(mapped) + 1, 64)
    sim = GS.Simulator(cf; lanes=L)
    for (j, k) in enumerate(mapped); GS.force!(sim, sites[k], Int(fl.faults[ids[k]].sa); lanes=j + 1); end
    lits = GS.Lit[]; keep = Int[]
    for (j, n) in enumerate(names)
        l = try GS.signal_lits(cf, n) catch; GS.Lit[] end
        (length(l) == 1 && l[1] > GS.LIT1 && GS.lit_index(l[1]) <= cf.nsrc) || continue
        push!(lits, l[1]); push!(keep, j)
    end
    idx = Int[GS.lit_index(l) for l in lits]
    obs = GS.observe_lits(cf; state=true)
    first_g = zeros(Int, length(ids))
    M = zeros(UInt64, sim.W, length(idx))
    tg = @elapsed for (pi, p) in enumerate(inputs)
        for (col, j) in enumerate(keep)
            v = (p[j] ⊻ GS.lit_inv(lits[col])) ? typemax(UInt64) : UInt64(0)
            @inbounds for w in 1:sim.W; M[w, col] = v; end
        end
        GS._write_sources!(sim, idx, M)
        GS.eval!(sim)
        for l in GS.lanes_of(GS.mismatch_lanes(sim, obs; ref=1))
            (2 <= l <= length(mapped) + 1) || continue
            k = mapped[l-1]
            first_g[k] == 0 && (first_g[k] = pi)
        end
    end
    same = count(k -> first_g[k] == first_a[k], mapped)
    diff = Int[k for k in mapped if first_g[k] != first_a[k]]
    by = Dict{String,Int}()
    for k in diff
        (inst, master, pin, _) = AT.fault_location(fl, ids[k])
        key = string(master, "/", pin, " ", first_a[k] == 0 ? "only GateSim detects" : first_g[k] == 0 ? "only ATPG detects" : "different pattern")
        by[key] = get(by, key, 0) + 1
    end
    detail = isempty(by) ? "" : join(("$(k): $(v)" for (k, v) in sort!(collect(by); by=x -> -x.second)[1:min(end, 8)]), "; ")
    top = ca.name
    println(io, join((basename(path), top, total, length(ids), length(mapped), npat, count(k -> first_a[k] > 0, mapped), count(k -> first_g[k] > 0, mapped), same, length(diff),
                      @sprintf("%.2f", ta), @sprintf("%.2f", tg), length(names) - length(keep), detail), '\t'))
    flush(io)
    @printf("%-34s faults %6d (of %d) mapped %6d  detected ATPG %6d GateSim %6d  same first pattern %6d  differ %d  [%.2f s / %.2f s] %s\n",
            basename(path), length(ids), total, length(mapped), count(k -> first_a[k] > 0, mapped), count(k -> first_g[k] > 0, mapped), same, length(diff), ta, tg, detail)
end

function main()
    out = ARGS[1]
    npat = parse(Int, arg("--patterns", "256")); maxf = parse(Int, arg("--max-faults", "32766"))
    liba = AT.read_cell_library(LIB); libg = GS.cell_functions(LIB)
    open(out, "w") do io
        println(io, join(("netlist", "top", "faults_total", "faults_used", "mapped", "patterns", "det_atpg", "det_gatesim", "same_first", "differ", "atpg_s", "gatesim_s",
                          "inputs_not_set", "differences"), '\t'))
        for a in ARGS[2:end]
            startswith(a, "--") && break
            parts = split(a, ",")
            try
                crosscheck(io, String(parts[1]), length(parts) > 1 ? String(parts[2]) : "-", npat, maxf, liba, libg)
            catch e
                println(basename(parts[1]), ": ", first(sprint(showerror, e), 300))
                println(io, join((basename(parts[1]), "", 0, 0, 0, npat, 0, 0, 0, 0, "", "", 0, "error: " * replace(first(sprint(showerror, e), 300), r"[\t\n]" => " ")), '\t'))
            end
        end
    end
end
main()
