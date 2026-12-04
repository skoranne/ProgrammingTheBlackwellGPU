# Gate-level logic simulation of mapped netlists, in the style of GEM (levelized and-inverter form,
# zero delay, two-state) and GL0AM (zero-delay pass, then delay-annotated re-simulation per cycle).
#
#   lib = GateSim.cell_functions(liberty)                    # cell functions from Liberty
#   c   = GateSim.compile_gate_netlist("top_synth.v", liberty)
#   sim = GateSim.Simulator(c; lanes=256)                    # 256 stimulus lanes, CPU threads
#   poke!(sim, "rst_n", 0); step!(sim); poke!(sim, "rst_n", 1)
#   randomize!(sim, ["a", "b"]); step!(sim); peek(sim, "y")
#
# CUDA: `using CUDA; include(GateSim.cuda_backend_path())`, then `Simulator(c; backend=:cuda, lanes=...)`.
module GateSim

import ..VerilogFrontend as VF
import ..HDLSim
import ..VerilogFrontend: poke!, peek          # one `poke!` / `peek` for RSim and for the gate simulator

export CellFn, cell_functions, read_cell_functions, write_cell_models,
       GNetlist, read_gate_netlist, gate_netlist, master_counts,
       CompiledNetlist, compile_netlist, compile_gate_netlist, MacroSpec, RamSpec, RamPort, openram_1rw1r,
       nlevels, ngates,
       Simulator, step!, run!, eval!, clock_edge!, observe!, reset_state!, poke!, peek, peek_words, randomize!,
       signal_lits, data_inputs, signature,
       FaultSite, fault_site, fault_sites, force!, release!, clear_forces!, observe_lits, mismatch_lanes, lanes_of,
       Trace, watch!, trace_values, compare_traces, write_vcd, activity_report, write_saif, reset_activity!,
       DelayModel, unit_delays, liberty_delays, with_input_delay, resimulate, DelayResult, net_toggles,
       port_lists, random_stimulus, iverilog_trace, rsim_trace, gatesim_trace, crosscheck, yosys_synth,
       iverilog_toggles, vcd_toggles, compare_toggles

include("liberty_fn.jl")
include("netlist.jl")
include("compile.jl")
include("sim.jl")
include("trace.jl")
include("delay.jl")
include("crosscheck.jl")

"Path of the CUDA backend file: `using CUDA; include(GateSim.cuda_backend_path())`."
cuda_backend_path() = joinpath(@__DIR__, "gpu", "cuda_backend.jl")

end # module
