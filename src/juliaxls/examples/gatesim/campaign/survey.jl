#!/usr/bin/env julia
# Survey of mapped gate netlists for the GateSim campaign: read and compile every file of a list and
# write one line per file (top, size of the compiled graph, clocks, reset guess, or the reason it is
# not simulated). The output is the manifest `campaign.jl` runs from.
#
#   julia --project=. examples/gatesim/campaign/survey.jl <list.txt> <out.tsv> [shard k n]
using JuliaXLS
const GS = JuliaXLS.GateSim

const LIB = get(ENV, "GATESIM_LIBERTY", joinpath(@__DIR__, "..", "..", "..", "tech", "sky130", "sky130_fd_sc_hd__tt_025C_1v80.lib"))

"Reset input by name: (port, active value) or nothing."
function guess_reset(c)
    for (nm, bits) in c.buses
        c.bus_dir[nm] === :output && continue
        length(bits) == 1 || continue
        l = lowercase(nm)
        occursin(r"^(a?rst|a?reset|nrst|nreset|rstn|resetn|rst_n|reset_n|a?resetn|rst_ni|rstb|rst_b|reset_b)$|(^|_)(a?rst|reset)(_n|n|_ni|_b)?$", l) || continue
        low = occursin(r"(_n|_ni|_b|rstn|resetn|rstb)$|^n(rst|reset)$", l)
        return (nm, low ? 0 : 1)
    end
    nothing
end

function survey_one(path::String, lib)
    t0 = time()
    nl = GS.read_gate_netlist(path)
    t1 = time()
    isempty(nl.cells) && return (status="no_cells", msg="no cell instances")
    mc = GS.master_counts(nl)
    macros = [GS.openram_1rw1r(m) for m in keys(mc) if occursin("sram", m) && !haskey(lib, m)]
    c = GS.compile_netlist(nl, lib; macros=macros)
    t2 = time()
    r = guess_reset(c)
    pl = GS.port_lists(c)
    (status="ok", top=c.top, cells=length(nl.cells), nodes=GS.ngates(c), levels=GS.nlevels(c), ffs=length(c.ff_s), latches=length(c.la_s),
     rams=length(macros), clocks=join(c.clocks, ","), reset=r === nothing ? "-" : string(r[1], ":", r[2]),
     inbits=sum(Int[w for (_, w) in pl.inputs]; init=0), outbits=sum(Int[w for (_, w) in pl.outputs]; init=0),
     two_phase=c.two_phase, negedge=any(g -> g.negedge, c.groups), warnings=length(c.warnings), read_s=t1 - t0, compile_s=t2 - t1)
end

function main()
    list = filter(!isempty, readlines(ARGS[1]))
    (k, n) = length(ARGS) >= 5 ? (parse(Int, ARGS[4]), parse(Int, ARGS[5])) : (1, 1)
    order = sortperm([filesize(p) for p in list]; rev=true)
    lib = GS.cell_functions(LIB)
    open(n == 1 ? ARGS[2] : string(ARGS[2], ".", k), "w") do io
        println(io, join(("path", "bytes", "status", "top", "cells", "nodes", "levels", "ffs", "latches", "rams", "clocks", "reset", "inbits", "outbits",
                          "two_phase", "negedge", "warnings", "read_s", "compile_s", "msg"), '\t'))
        for (j, i) in enumerate(order)
            (j - 1) % n == k - 1 || continue
            p = list[i]
            r = try
                survey_one(p, lib)
            catch e
                (status="error", msg=replace(first(sprint(showerror, e), 300), r"[\t\n]" => " "))
            end
            if r.status == "ok"
                println(io, join((p, filesize(p), "ok", r.top, r.cells, r.nodes, r.levels, r.ffs, r.latches, r.rams, r.clocks, r.reset, r.inbits, r.outbits,
                                  r.two_phase, r.negedge, r.warnings, round(r.read_s, digits=2), round(r.compile_s, digits=2), ""), '\t'))
            else
                println(io, join((p, filesize(p), r.status, "", 0, 0, 0, 0, 0, 0, "", "-", 0, 0, false, false, 0, 0, 0, r.msg), '\t'))
            end
            flush(io)
        end
    end
end
main()
