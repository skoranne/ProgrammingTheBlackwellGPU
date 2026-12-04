#!/usr/bin/env julia
# JuliaXLS.GateSim end to end on one design: synthesize (Yosys / ABC, SKY130), compile the netlist to a
# levelized AND / XOR graph, and check the simulator against Icarus Verilog (same netlist with cell
# models generated from Liberty, and the RTL) and against VerilogFrontend.RSim. Then: VCD, switching
# activity / SAIF, delay-annotated re-simulation (glitch counts, checked against Icarus with the same
# delays), and a random-pattern stuck-at fault simulation through the fault hook.
#
#   julia -t auto --project=. examples/gatesim/run_gatesim.jl                       # GCD16, ai_mac_relu_stage, a common block
#   julia -t auto --project=. examples/gatesim/run_gatesim.jl <rtl.v> <top> [reset_port:active_value]
#
# Artifacts: ~/OSS_DOWNLOADS/juliaxls_experiments/gatesim/<top>/ (JULIAXLS_EXP_OUT overrides).
using JuliaXLS
using Printf
const GS = JuliaXLS.GateSim
const VF = JuliaXLS.VerilogFrontend
const PI = JuliaXLS.PhysicalImplementation

const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
const LIB = joinpath(ROOT, "tech", "sky130", "sky130_fd_sc_hd__tt_025C_1v80.lib")
const OUT = joinpath(get(ENV, "JULIAXLS_EXP_OUT", joinpath(homedir(), "OSS_DOWNLOADS", "juliaxls_experiments")), "gatesim")

report(io, args...) = (println(args...); println(io, args...))

function run_design(rtl::String, top::String; reset=nothing, sv::Bool=false, cycles::Int=400, lanes::Int=4, rsim::Bool=true,
                    property=nothing, period_ps::Int=20_000)
    wd = joinpath(OUT, top); mkpath(wd)
    io = open(joinpath(wd, "report.txt"), "w")
    report(io, "== ", top, " (", relpath(rtl, ROOT), ")")
    lib = GS.cell_functions(LIB)
    syn = GS.yosys_synth(rtl, top, LIB, joinpath(wd, top * "_synth.v"); sv=sv)
    nl = GS.read_gate_netlist(syn)
    c = GS.compile_netlist(nl, lib)
    report(io, c)
    foreach(w -> report(io, "  warning: ", w), c.warnings)
    pl = GS.port_lists(c)
    stims = [GS.random_stimulus(pl.inputs, cycles; seed=100 + l, reset=reset, reset_again=reset === nothing ? 0.0 : 0.02) for l in 1:lanes]

    # --- equivalence
    models = GS.write_cell_models(joinpath(wd, "cells.v"), lib, keys(GS.master_counts(nl)))
    r = GS.crosscheck(c, stims, GS.iverilog_trace([syn, models], top, pl.inputs, pl.outputs, c.clocks, stims; workdir=joinpath(wd, "iv_gate")))
    report(io, @sprintf("iverilog, mapped netlist : %d mismatches, %d bits compared, %d unknown in the reference", length(r.mismatches), r.compared_bits, r.unknown_bits))
    ok = isempty(r.mismatches)
    r = GS.crosscheck(c, stims, GS.iverilog_trace([rtl], top, pl.inputs, pl.outputs, c.clocks, stims; workdir=joinpath(wd, "iv_rtl")))
    report(io, @sprintf("iverilog, RTL            : %d mismatches, %d bits compared, %d unknown in the reference", length(r.mismatches), r.compared_bits, r.unknown_bits))
    ok &= isempty(r.mismatches)
    if rsim
        d = VF.elaborate(VF.parse_verilog_file(rtl); top=top)
        refs = [GS.rsim_trace(d.modules[d.tops[1]], pl.inputs, pl.outputs, c.clocks, s) for s in stims[1:min(2, end)]]
        r = GS.crosscheck(c, stims[1:length(refs)], refs)
        report(io, @sprintf("RSim, RTL                : %d mismatches, %d bits compared, %d unknown in the reference", length(r.mismatches), r.compared_bits, r.unknown_bits))
        ok &= isempty(r.mismatches)
    end
    cf = GS.compile_netlist(nl, lib; faultable=true)
    (_, t0) = GS.gatesim_trace(c, stims); (_, tf) = GS.gatesim_trace(cf, stims)
    same = all(l -> isempty(GS.compare_traces(tf, t0; lane=l)), 1:lanes)
    report(io, "faultable compilation    : ", GS.ngates(cf), " nodes (", cf.nbuf, " buffers), outputs ", same ? "identical" : "DIFFERENT")
    ok &= same

    # --- property of a closed machine: N clocks after reset, out == target
    if property !== nothing
        (n, target) = property
        sim = GS.Simulator(c)
        GS.poke!(sim, "rst", 1); GS.run!(sim, 2); GS.poke!(sim, "rst", 0)
        el = @elapsed GS.run!(sim, n)
        GS.eval!(sim)
        got = GS.peek(sim, "out", 1)
        report(io, @sprintf("property                 : %d clocks after reset out = 0x%x, expected 0x%x: %s (%.0f cycles/s, 64 lanes)", n, got, target,
                            got == target ? "holds" : "FAILS", n / el))
        ok &= got == target
    end

    # --- VCD and activity of lane 1
    sim = GS.Simulator(c; lanes=64, activity=true)
    tr = GS.watch!(sim, :ports)
    pl = GS.port_lists(c)
    for k in 1:cycles
        for (nm, _) in pl.inputs; GS.poke!(sim, nm, BigInt[stims[(l-1)%lanes+1][nm][k] for l in 1:64]); end
        GS.step!(sim)
    end
    GS.write_vcd(joinpath(wd, top * ".vcd"), tr; clock=isempty(c.clocks) ? "" : c.clocks[1])
    act = GS.activity_report(sim)
    GS.write_saif(joinpath(wd, top * ".saif"), sim; period_ps=period_ps)
    report(io, @sprintf("activity (zero delay)    : %d nets, mean toggle rate %.4f per cycle, %d cycles x %d lanes", length(act.names), sum(act.rate) / max(1, length(act.rate)), cycles, 64))

    # --- delay-annotated re-simulation, checked against iverilog with the same delays
    if !c.two_phase && isempty(c.la_s) && !any(g -> g.negedge, c.groups)
        cd = GS.compile_netlist(nl, lib; own_nets=true)
        db = PI.load_liberty_timing(PI.load_tech_spec(joinpath(ROOT, "tech", "sky130_tech.json")))
        dm = GS.with_input_delay(cd, GS.liberty_delays(cd, nl, db; round_ps=true), 1)
        # reset only at the start: an asynchronous reset inside the run is not timed (see AGENTS.md)
        tst = [GS.random_stimulus(pl.inputs, cycles; seed=300 + l, reset=reset) for l in 1:lanes]
        sd = GS.Simulator(cd; lanes=64)
        src = GS.watch!(sd, :sources)
        for k in 1:cycles
            for (nm, _) in pl.inputs; GS.poke!(sd, nm, BigInt[tst[(l-1)%lanes+1][nm][k] for l in 1:64]); end
            GS.step!(sd)
        end
        from = 4
        el = @elapsed res = GS.resimulate(cd, src, dm; lanes=1:lanes, cycles=from:cycles, period_ps=period_ps)
        glitch = sum(Int, res.toggles) - sum(Int, res.functional)
        report(io, @sprintf("re-simulation (liberty)  : %d samples in %.2f s; %d transitions, %d of them glitches (%.1f%%); latest %.0f ps; %d late; %d inconsistent",
                            res.samples, el, sum(Int, res.toggles), glitch, 100 * glitch / max(1, sum(Int, res.toggles)), res.latest_ps, res.late, res.inconsistent))
        ok &= res.inconsistent == 0
        r1 = GS.resimulate(cd, src, dm; lanes=1:1, cycles=from:cycles)
        ref = GS.iverilog_toggles(syn, top, cd, lib, dm, tst[1]; period_ps=period_ps, workdir=joinpath(wd, "iv_timed"), from=from)
        cmp = GS.compare_toggles(cd, r1.toggles, ref)
        report(io, @sprintf("iverilog with delays     : %d of %d nets have the same transition count (lane 1: %d here, %d in iverilog)", cmp.equal, cmp.nets, cmp.total, cmp.total_ref))
        for (nm, a, b) in cmp.worst[1:min(3, end)]; report(io, "    ", nm, ": ", a, " here, ", b, " in iverilog"); end
        GS.write_saif(joinpath(wd, top * "_glitch.saif"), sim; period_ps=period_ps)
    else
        report(io, "re-simulation            : skipped (latches, falling-edge flops or clock used as data)")
    end

    # --- random-pattern stuck-at fault simulation: lane 1 is the good machine, one fault per other lane
    sites = GS.fault_sites(cf)
    nf = 2 * length(sites)
    L = 64 * cld(nf + 1, 64)
    fs = GS.Simulator(cf; lanes=L)
    for (k, s) in enumerate(sites)
        GS.force!(fs, s, 0; lanes=2k); GS.force!(fs, s, 1; lanes=2k + 1)
    end
    data = GS.data_inputs(cf)
    if reset !== nothing
        GS.poke!(fs, reset.first, reset.second); GS.step!(fs); GS.poke!(fs, reset.first, 1 - reset.second)
        data = filter(!=(reset.first), data)
    end
    det = zeros(UInt64, fs.W)
    npat = 256
    el = @elapsed for _ in 1:npat
        isempty(data) || GS.randomize!(fs, data; seed=3, same=true)
        GS.eval!(fs)
        det .|= GS.mismatch_lanes(fs; ref=1)
        GS.step!(fs)
    end
    nd = length(filter(l -> 2 <= l <= nf + 1, GS.lanes_of(det)))
    report(io, @sprintf("fault simulation         : %d stuck-at faults on %d sites, %d random cycles, %d detected at the outputs (%.1f%%), %.2f s",
                        nf, length(sites), npat, nd, 100 * nd / nf, el))
    report(io, ok ? "RESULT: PASS" : "RESULT: FAIL")
    close(io)
    ok
end

function main()
    GS.yosys_available() && GS.iverilog_available() || error("this example needs yosys and iverilog on PATH")
    if !isempty(ARGS)
        reset = length(ARGS) >= 3 ? (String(split(ARGS[3], ":")[1]) => parse(Int, split(ARGS[3], ":")[2])) : nothing
        return run_design(abspath(ARGS[1]), ARGS[2]; reset=reset, sv=endswith(ARGS[1], ".sv")) ? 0 : 1
    end
    ok = run_design(joinpath(ROOT, "examples", "gcd16.v"), "GCD16"; reset="rst_n" => 0)
    ok &= run_design(joinpath(ROOT, "examples", "ai_mac_relu_stage.v"), "ai_mac_relu_stage"; cycles=200)
    # common block suite: FIR, Julia machine form compiled by XLS; "16000 clocks after reset out == 0xFF0FF0"
    cb = joinpath(ROOT, "examples", "common_blocks", "generated", "fir_t4_w12")
    ok &= run_design(joinpath(cb, "fir_t4_w12_jl.v"), "fir_t4_w12_jl"; reset="rst" => 1, cycles=300, rsim=false, property=(16000, 0xFF0FF0))
    ok &= run_design(joinpath(cb, "fir_t4_w12_sv.sv"), "fir_t4_w12_sv"; reset="rst" => 1, cycles=300, sv=true, rsim=true, property=(16000, 0xFF0FF0))
    println(ok ? "ALL PASS" : "SOME CHECKS FAILED")
    ok ? 0 : 1
end
exit(main())
