# POT3D PCG solver core through the JuliaXLS sequential HLS flow (and, with physical=true, placement /
# wire-delay feedback while scheduling).
#
#   julia -t auto --project=<bsc_julia> src/pot3d_pcg_hls.jl [period_ns] [physical]
#
# The design is the plain Julia function `pot3d_pcg` of pot3d_pcg.jl.  This file
#   1. builds a small POT3D mesh, operator, Float32-stored preconditioner and the validation right-hand
#      side with the Julia port (pot3d_ref.jl = workloads/pot3d/pot3d.jl, the POT3D v4.6 validation solve),
#   2. runs `pot3d_pcg` natively and checks it bit for bit against the port's pcg! (one partial sum),
#   3. synthesizes it, runs the machine for a few iterations on the same data and checks it bit for bit,
#   4. optionally replays the generated Verilog in Icarus Verilog.
# `juliaxls_design(out_dir; period_ns, physical)` is the entry point of the flow dashboard.

using JuliaXLS, Random
include(joinpath(@__DIR__, "softf64.jl"))                      # binary64 in integer Julia (the front end has no Float64)
include(joinpath(@__DIR__, "pot3d_pcg.jl"))                    # the design: ordinary Julia
include(joinpath(@__DIR__, "pot3d_ref.jl"))                    # module Pot3D: the Julia port (reference)

const P3_NR, P3_NT, P3_NP = 6, 8, 10                           # grid incl. boundaries (memory sizes)
const P3_N = (P3_NR - 2) * (P3_NT - 2) * (P3_NP - 2)
@jxls do_not_synthesize pot3d_types() = (xax=P3_NR * P3_NT * P3_NP, a=7 * P3_N, ai=P3_N, x=P3_N, r=P3_N, p=P3_N, ap=P3_N,
                                        br0=P3_NT * P3_NP, br1=P3_NT * P3_NP, dph=P3_NP)

# Mesh, operator, preconditioner and right-hand side of POT3D's validation case on an nr x nt x np grid.
@jxls do_not_synthesize function pot3d_case(nr=P3_NR, nt=P3_NT, np=P3_NP; prec32=true)
    P = Pot3D; R = Float64
    m = P.build_mesh(Int32(nr), Int32(nt), Int32(np))
    n1, n2, n3 = nr - 2, nt - 2, np - 2
    a = zeros(R, n1, n2, n3, 7); P.load_matrix!(a, m)
    a_i = zeros(R, n1, n2, n3); P.load_prec!(a_i, a, prec32)
    br0, br1 = P.validation_flux(m)
    s = P.State(zeros(R, nr, nt, np), a, a_i, br0, br1, zeros(R, nr), zeros(R, nr), copy(m.dph),
                zeros(R, n1, n2, n3), zeros(R, n1, n2, n3), zeros(R, n1, n2, n3), zeros(R, n1, n2, n3), zeros(R, 1))
    N = Int32(n1 * n2 * n3); be = P.CPU()
    fill!(s.xax, 0.0); fill!(s.x, 0.0)                         # potfld: rhs = -A(boundary values)
    P.set_boundary_points!(be, s, m, 1.0); P.seam!(be, s, m); P.dsq!(be, s.r, s, m); P.each1(P.pt_neg, be, N, s.r)
    return (m=m, s=s, N=N)
end

# The design's arguments for case c (fresh copies of every memory).
@jxls do_not_synthesize function pcg_args(c; epscg=1e-9, ncgmax=10_000)
    s, m = c.s, c.m
    U(v) = reinterpret(UInt64, v)
    return (U.(vec(s.xax)), U.(vec(s.a)), U.(vec(s.a_i)), U.(vec(s.x)), U.(vec(s.r)), zeros(UInt64, length(s.r)), zeros(UInt64, length(s.r)),
            U.(vec(s.br0)), U.(vec(s.br1)), U.(s.dph), UInt32(m.nr), UInt32(m.nt), UInt32(m.np), U(m.dr1), U(m.drn),
            U(1.0 / (2.0 * pi)), U(epscg^2), UInt32(ncgmax))
end

# The port's pcg! on a copy of case c: (iterations, x, r).
@jxls do_not_synthesize function ref_pcg(c; epscg=1e-9, ncgmax=10_000)
    P = Pot3D; s0 = c.s
    s = P.State(copy(s0.xax), s0.a, s0.a_i, s0.br0, s0.br1, zeros(length(s0.sum0)), zeros(length(s0.sum1)), s0.dph,
                copy(s0.x), copy(s0.r), zero(s0.p), zero(s0.ap), zeros(1))
    ncg, epsn, _ = P.pcg!(P.CPU(), s, c.m, c.N; epscg=epscg, ncgmax=ncgmax)
    return (ncg, vec(s.x), vec(s.r))
end

@jxls do_not_synthesize bits(v) = reinterpret(UInt64, v)
# random and special binary64 operand pairs (bit patterns) for the FPU blocks
@jxls do_not_synthesize function fp_operands(rng)
    sp = (0.0, -0.0, Inf, -Inf, NaN, 5e-324, -5e-324, 2.2250738585072014e-308, 1.7976931348623157e308, 1.0, -1.0, 0.5, 3.0)
    r() = (u = rand(rng); u < 0.15 ? bits(rand(rng, sp)) : u < 0.35 ? rand(rng, UInt64) :
           u < 0.45 ? rand(rng, UInt64) & 0x801FFFFFFFFFFFFF : bits(randn(rng) * 10.0^rand(rng, -30:30)))
    return (r(), r())
end
# (name => width) of the input and output ports of `module top` in a Verilog file (clock and reset excluded)
@jxls do_not_synthesize function top_ports(vfile, top)
    src = read(vfile, String)
    hdr = match(Regex("module \\Q$(top)\\E\\((.*?)\\);", "s"), src)[1]
    ins = Pair{String,Int}[]; outs = Pair{String,Int}[]
    for m in eachmatch(r"(input|output) wire (?:\[(\d+):0\] )?(\w+)", hdr)
        name = m[3]; w = m[2] === nothing ? 1 : parse(Int, m[2]) + 1
        name in ("clk", "rst_n") && continue
        push!(m[1] == "input" ? ins : outs, name => w)
    end
    return ins, outs
end
@jxls do_not_synthesize design_source() = read(joinpath(@__DIR__, "softf64.jl"), String) * read(joinpath(@__DIR__, "pot3d_pcg.jl"), String)

# Each floating-point block function (FPU unit) against its Julia function, cycle by cycle. In the design a
# block leaves its multipliers to the caller (one set of units for the tree), so it cannot run alone: the check
# builds the same function, with the same argument types and constant arguments (`2.0 * x`), as a standalone
# machine. The composed design is checked as a whole by the machine run and by Icarus Verilog.
@jxls do_not_synthesize function block_checks(sm; vectors::Int=2000, period_ns::Real=10.0)
    out = String[]; seen = Set{Any}()
    src = design_source()
    for ch in sm.children
        key = ch.key
        while key[1] isa Tuple; key = key[1]; end      # (key, n) for a replicated instance
        f, fixed, types = key
        key in seen && continue
        push!(seen, key)
        bsm = sequential_machine(src; top=f, name="chk_$(ch.inst)", types=NamedTuple(types), fixed=NamedTuple(fixed), period_ns=period_ns)
        fx = Dict{Symbol,Any}(fixed)
        full = JuliaXLS.Sequential._eval_function(src, f)
        names = Base.method_argnames(first(methods(full)))[2:end]
        free = bsm.signature
        func = (a...) -> Base.invokelatest(full, (haskey(fx, n) ? fx[n] : a[findfirst(==(n), free)] for n in names)...)
        gen = rng -> (ops = fp_operands(rng); Tuple(ops[i] for i in 1:length(free)))
        cs = JuliaXLS.Sequential.seq_cosim(src, bsm; vectors=vectors, gen=gen, func=func, rng=MersenneTwister(7))
        what = isempty(fx) ? "" : " with " * join(("$(k) = $(repr(v))" for (k, v) in fx), ", ") * " fixed"
        cs.failed == 0 || error("block $(f)$(what): $(cs.failed) of $(cs.passed + cs.failed) vectors differ from the Julia function")
        push!(out, "block $(f)$(what) ($(ch.inst)), built as a standalone machine: equals the Julia function on $(cs.passed) random and special binary64 operands")
    end
    return out
end

"Entry point of the flow dashboard: check `pot3d_pcg`, synthesize it for the clock period, check the machine."
function juliaxls_design(out_dir::AbstractString; period_ns::Real=10.0, physical::Bool=false, machine_iters::Int=2,
                         iverilog::Bool=false, block_vectors::Int=2000, iv_clocks::Int=50_000)
    checks = String[]
    # 1. native design vs the Julia port, to convergence, on the build grid and a smaller one
    for (nr, nt, np) in ((P3_NR, P3_NT, P3_NP), (5, 6, 7))
        c = pot3d_case(nr, nt, np)
        args = pcg_args(c)
        ncg, epssq = pot3d_pcg(args...)
        rn, rx, rr = ref_pcg(c)
        (ncg == rn && args[4] == bits(rx) && args[5] == bits(rr)) ||
            error("pot3d_pcg differs from the Julia port's pcg! on $(nr)x$(nt)x$(np) ($(ncg) vs $(rn) iterations)")
        push!(checks, "pot3d_pcg run by Julia is bit-identical to the POT3D Julia port's pcg! on the $(nr)x$(nt)x$(np) validation case: $(ncg) iterations to epscg = 1e-9, x and r equal in every bit")
    end
    # 2. synthesis
    r = sequential_build(design_source(), out_dir; top=:pot3d_pcg, name="pot3d_pcg_hls",
                         types=pot3d_types(), blocks=(:f64_add, :f64_mul, :f64_div),
                         period_ns=period_ns, physical=physical)
    sm, bld = r.machine, r.build
    # 3. the machine for `machine_iters` iterations vs the port
    c = pot3d_case()
    args = pcg_args(c; ncgmax=machine_iters)
    stim = Dict{Symbol,BigInt}[]; expd = Dict{Symbol,BigInt}[]
    # ports of the composed top, for the first iv_clocks clocks (a full trace is ~40 BigInts per clock: tens of GB)
    rec = iverilog ? ((i, o) -> length(stim) < iv_clocks && (push!(stim, copy(i)); push!(expd, copy(o)))) : nothing
    got, clocks = seq_run(sm, args...; trace=rec)
    want = pot3d_pcg(pcg_args(c; ncgmax=machine_iters)...)
    rn, rx, rr = ref_pcg(c; ncgmax=machine_iters)
    (got[1] == want[1] == rn && UInt64(got[2]) == want[2] && args[4] == bits(rx) && args[5] == bits(rr)) ||
        error("pot3d_pcg_hls: the machine differs from the reference after $(machine_iters) iterations")
    push!(checks, "the synthesized machine is bit-identical to the port after $(machine_iters) PCG iterations on the $(P3_NR)x$(P3_NT)x$(P3_NP) case (x, r, epssq); $(clocks) clocks, $(round(clocks / (machine_iters + 1) / P3_N, digits=1)) clocks per point per iteration")
    # 4. every floating-point block (the shared FPU units) against its Julia function, cycle by cycle (FastSim + seq_run)
    append!(checks, block_checks(sm; vectors=block_vectors, period_ns=period_ns))
    if iverilog && Sys.which("iverilog") !== nothing
        ins, outs = top_ports(bld.verilog_path, sm.name)          # the composed top (main machine + FPU blocks)
        JuliaXLS.MealyXLS.write_vector_testbench(out_dir, sm.name, ins, outs, stim, expd)
        ok, cyc, bad, _ = JuliaXLS.MealyXLS.run_iverilog(out_dir, ["tb_" * sm.name * ".v", sm.name * ".v"]; top="tb_" * sm.name)
        (ok && bad == 0 && cyc == length(stim)) || error("$(sm.name): the XLS Verilog differs from the machine model ($(bad) of $(cyc) clocks)")
        push!(checks, "the XLS Verilog equals the machine on every port in each of the first $(cyc) of its $(clocks) clocks (Icarus Verilog)")
    end
    return (top = sm.name, verilog = [bld.verilog_path], ir = bld.opt_ir_path, clock_port = "clk", checks = checks,
            schedule = "scheduled for a $(period_ns) ns clock by the ILP: $(length(sm.states)) regions, $(sm.hls.fsm_states) states",
            schedule_table = seq_schedule_table(sm), registers = sum(t.w for (_, t, _) in sm.machine.states),
            measured = r.measured, met = r.met, how = r.how, machine = sm, clocks = clocks,
            physical = r.physical, wire_factor = r.wire_factor, rounds = r.rounds)
end

if abspath(PROGRAM_FILE) == @__FILE__
    period = length(ARGS) >= 1 ? parse(Float64, ARGS[1]) : 10.0
    phys = length(ARGS) >= 2 ? parse(Bool, ARGS[2]) : true
    out = mkpath(joinpath(get(ENV, "JULIAXLS_EXP_OUT", joinpath(homedir(), "OSS_DOWNLOADS", "juliaxls_experiments")), "pot3d_pcg_hls", "p$(round(Int, 10period))"))
    r = juliaxls_design(out; period_ns=period, physical=phys)
    println(seq_schedule(r.machine))
    foreach(c -> println("check: ", c), r.checks)
    println("mapped: ", round(Int, r.measured.delay_ps), " ps, ", round(Int, r.measured.area_um2), " um^2, ", r.measured.flops, " flip-flops; ",
            r.met ? "meets" : "MISSES", " the ", period, " ns clock (", r.how, ")")
    println("RTL: ", r.verilog[1])
end
