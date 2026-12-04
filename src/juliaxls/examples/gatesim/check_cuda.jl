#!/usr/bin/env julia
# CPU / CUDA consistency of JuliaXLS.GateSim on the small designs of test/test_gatesim.jl: values per
# cycle, asynchronous set / reset, the settle loop (latch + clock gate), the RAM model, forced faults
# and the activity counters must be identical on both backends.
#
#   julia -t auto --project=. examples/gatesim/check_cuda.jl          (needs CUDA.jl in the session's load path)
using Test
using JuliaXLS
using CUDA
const GS = JuliaXLS.GateSim
include(GS.cuda_backend_path())
include(joinpath(@__DIR__, "..", "..", "test", "test_gatesim.jl"))       # also runs the CPU tests on this host
const T = GateSimTests

@testset "GateSim CUDA backend == CPU backend" begin
    lib = GS.cell_functions(T.LIB)
    dir = mktempdir()
    for (name, text, macros, reset) in (("counter", T.COUNTER, GS.MacroSpec[], "rst_n" => 0), ("gated", T.GATED, GS.MacroSpec[], nothing),
                                        ("ramtop", T.RAMTOP, [GS.openram_1rw1r("myram_1rw1r_16x16_8")], nothing))
        nl = GS.read_gate_netlist(T.netlist(dir, name, text))
        for faultable in (false, true)
            c = GS.compile_netlist(nl, lib; macros=macros, faultable=faultable)
            pl = GS.port_lists(c)
            stims = [GS.random_stimulus(pl.inputs, 120; seed=7 + l, reset=reset, reset_again=reset === nothing ? 0.0 : 0.05) for l in 1:130]
            (s1, t1) = GS.gatesim_trace(c, stims; activity=true)
            (s2, t2) = GS.gatesim_trace(c, stims; backend=:cuda, activity=true)
            @test t1.frames == t2.frames
            @test GS.signature(s1) == GS.signature(s2)
            a1 = GS.activity_report(s1); a2 = GS.activity_report(s2)
            @test a1.toggles == a2.toggles && a1.p1 == a2.p1
            if faultable
                sites = GS.fault_sites(c)
                sims = (GS.Simulator(c; lanes=256), GS.Simulator(c; lanes=256, backend=:cuda))
                det = Vector{UInt64}[]
                for s in sims
                    for (k, site) in enumerate(sites[1:min(end, 127)])
                        GS.force!(s, site, k & 1; lanes=2k)                # stuck-at-0 / 1 alternating, odd lanes fault-free
                        GS.force!(s, site, 1 - (k & 1); lanes=2k + 1 <= 256 ? 2k + 1 : 2k)
                    end
                    reset === nothing || (GS.poke!(s, reset.first, reset.second); GS.step!(s); GS.poke!(s, reset.first, 1 - reset.second))
                    acc = zeros(UInt64, s.W)
                    for _ in 1:40
                        GS.randomize!(s, filter(n -> reset === nothing || n != reset.first, GS.data_inputs(c)); seed=5, same=true)
                        GS.eval!(s)
                        acc .|= GS.mismatch_lanes(s; ref=1)
                        GS.step!(s)
                    end
                    push!(det, acc)
                end
                @test det[1] == det[2]
                @test GS.signature(sims[1]) == GS.signature(sims[2])
                println(name, ": ", count_ones(det[1][1]) + sum(count_ones, det[1][2:end]), " of ", 2 * min(length(sites), 127), " forced lanes detected at the outputs")
            end
        end
    end
end
