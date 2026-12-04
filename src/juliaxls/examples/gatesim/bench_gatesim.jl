#!/usr/bin/env julia
# Throughput of JuliaXLS.GateSim on a mapped netlist: CPU threads and (with CUDA.jl in the session) CUDA.
#
#   julia -t auto --project=. examples/gatesim/bench_gatesim.jl <netlist.v> [--liberty lib] [--reset rst_n:0]
#         [--lanes 64,1024,16384] [--cycles 50] [--backend cpu,cuda] [--activity] [--faultable] [--block words] [--csv out.csv]
#
# Stimulus: the reset input is active for two cycles, then every data input is re-randomized each cycle
# (the same bits on every backend), so the signatures of the backends must agree.
using JuliaXLS
const GS = JuliaXLS.GateSim

if any(a -> occursin("cuda", a), ARGS)
    @eval using CUDA
    include(GS.cuda_backend_path())
end

function arg(name, default)
    i = findfirst(==(name), ARGS)
    i === nothing ? default : ARGS[i+1]
end
flag(name) = name in ARGS

function main()
    isempty(ARGS) && error("usage: bench_gatesim.jl <netlist.v> [options]")
    netlist = ARGS[1]
    liberty = arg("--liberty", joinpath(@__DIR__, "..", "..", "tech", "sky130", "sky130_fd_sc_hd__tt_025C_1v80.lib"))
    lanes = parse.(Int, split(arg("--lanes", "64,1024,4096"), ","))
    ncyc = parse(Int, arg("--cycles", "40"))
    backends = Symbol.(split(arg("--backend", "cpu"), ","))
    rst = arg("--reset", "")
    t0 = time()
    nl = GS.read_gate_netlist(netlist)
    lib = GS.cell_functions(liberty)
    macros = [GS.openram_1rw1r(m) for m in keys(GS.master_counts(nl)) if occursin("sram", m) && !haskey(lib, m)]
    c = GS.compile_netlist(nl, lib; macros=macros, faultable=flag("--faultable"))
    println(c)
    println("read + compile: ", round(time() - t0, digits=1), " s; threads: ", Threads.nthreads())
    foreach(w -> println("  warning: ", w), c.warnings)
    data = GS.data_inputs(c)
    rname = ""; ractive = 0
    if !isempty(rst)
        (rname, ra) = split(rst, ":"); ractive = parse(Int, ra)
        data = filter(!=(rname), data)
    end
    rows = String[]
    println(rpad("backend", 8), lpad("lanes", 8), lpad("cycles", 8), lpad("s/cycle", 12), lpad("cycles/s", 11),
            lpad("lane-cyc/s", 12), lpad("G evals/s", 11), "  signature")
    for L in lanes, be in backends
        sim = be === :cpu ? GS.Simulator(c; lanes=L, activity=flag("--activity"), block_words=parse(Int, arg("--block", "0"))) :
                            GS.Simulator(c; lanes=L, backend=be, activity=flag("--activity"))
        function go(n)
            GS.run!(sim, n; random=data, seed=11)
            be === :cuda && Main.CUDA.synchronize()
        end
        if !isempty(rname)
            GS.poke!(sim, rname, ractive); GS.run!(sim, 2; random=data, seed=11); GS.poke!(sim, rname, 1 - ractive)
        end
        go(2)                                                   # warm-up (compilation)
        n = L >= 65536 ? max(4, ncyc ÷ 4) : ncyc
        t = @elapsed go(n)
        sig = GS.signature(sim)
        ev = n * sim.lanes * GS.ngates(c) / t
        println(rpad(String(be), 8), lpad(sim.lanes, 8), lpad(n, 8), lpad(round(t / n, sigdigits=4), 12), lpad(round(n / t, sigdigits=4), 11),
                lpad(round(n * sim.lanes / t, sigdigits=4), 12), lpad(round(ev / 1e9, sigdigits=4), 11), "  ", string(sig, base=16))
        push!(rows, join((be, sim.lanes, n, t / n, n / t, n * sim.lanes / t, ev, string(sig, base=16)), ","))
        sim = nothing; GC.gc()
        be === :cuda && Main.CUDA.reclaim()
    end
    out = arg("--csv", "")
    if !isempty(out)
        mkpath(dirname(abspath(out)))
        open(out, "w") do io
            println(io, "backend,lanes,cycles,s_per_cycle,cycles_per_s,lane_cycles_per_s,node_evals_per_s,signature")
            foreach(r -> println(io, r), rows)
        end
    end
end
main()
