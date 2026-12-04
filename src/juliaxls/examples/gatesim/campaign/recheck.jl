#!/usr/bin/env julia
# Compile every netlist of the manifest again and list those the current GateSim rejects
# (netlists that passed an earlier survey and are now reported as defective).
#   julia --project=. examples/gatesim/campaign/recheck.jl <campaign_dir>
using JuliaXLS
const GS = JuliaXLS.GateSim
const LIB = get(ENV, "GATESIM_LIBERTY", joinpath(@__DIR__, "..", "..", "..", "tech", "sky130", "sky130_fd_sc_hd__tt_025C_1v80.lib"))
function main()
    dir = ARGS[1]
    lib = GS.cell_functions(LIB)
    rows = [split(l, '\t') for l in readlines(joinpath(dir, "manifest.tsv"))[2:end] if !isempty(l)]
    out = Vector{String}(undef, length(rows))
    Threads.@threads for i in eachindex(rows)
        r = rows[i]
        out[i] = try
            nl = GS.read_gate_netlist(joinpath(dir, "netlists", r[2]))
            macros = [GS.openram_1rw1r(m) for m in keys(GS.master_counts(nl)) if occursin("sram", m) && !haskey(lib, m)]
            GS.compile_netlist(nl, lib; macros=macros)
            ""
        catch e
            replace(first(sprint(showerror, e), 300), r"[\t\n]" => " ")
        end
    end
    open(joinpath(dir, "defective.tsv"), "w") do io
        println(io, "id\tpath\treason")
        for (i, r) in enumerate(rows); isempty(out[i]) || println(io, r[1], '\t', r[12], '\t', out[i]); end
    end
    println(count(!isempty, out), " of ", length(rows), " netlists rejected")
end
main()
