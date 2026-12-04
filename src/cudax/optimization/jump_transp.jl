# jump_transp.jl: the transportation LP written once in JuMP and solved by cuOpt.jl (GPU) and HiGHS.jl
# (Arm CPU) by changing the optimizer.  Run under cudax_env.sh (LD_LIBRARY_PATH must reach
# libcuopt_mathopt):  jlcudax jump_transp.jl NS ND ROUNDS
using JuMP, cuOpt, HiGHS, Random, Printf

function transport(opt, ns, nd; seed = 1, attrs = ())
    rng = Xoshiro(seed)
    ps, pd = rand(rng, ns, 2), rand(rng, nd, 2)
    c = [hypot(ps[i, 1] - pd[j, 1], ps[i, 2] - pd[j, 2]) for i in 1:ns, j in 1:nd]
    dem = rand(rng, 10:100, nd)
    w = rand(rng, ns); sup = ceil.(1.1 * sum(dem) .* w ./ sum(w))
    m = Model(opt); set_silent(m)
    for (k, v) in attrs; set_attribute(m, k, v); end
    @variable(m, x[1:ns, 1:nd] >= 0)
    @constraint(m, [i = 1:ns], sum(x[i, :]) <= sup[i])
    @constraint(m, [j = 1:nd], sum(x[:, j]) >= dem[j])
    @objective(m, Min, sum(c .* x))
    return m
end

ns, nd, R = parse.(Int, ARGS[1:3])
for (name, opt, attrs) in (("cuopt_pdlp", cuOpt.Optimizer, ("method" => 1,)),
                           ("cuopt_barrier", cuOpt.Optimizer, ("method" => 3,)),
                           ("highs", HiGHS.Optimizer, ("threads" => 20,)))
    for r in 0:R                       # round 0: compilation of the JuMP / MOI methods, CUDA context
        tb = @elapsed m = transport(opt, ns, nd; attrs)
        ts = @elapsed optimize!(m)
        r == 0 && continue
        @printf("{\"api\":\"JuMP\",\"solver\":\"%s\",\"ns\":%d,\"nd\":%d,\"round\":%d,\"build_s\":%.4f,\"optimize_s\":%.4f,\"solve_time\":%.4f,\"status\":\"%s\",\"obj\":%.10g}\n",
                name, ns, nd, r, tb, ts, solve_time(m), termination_status(m), objective_value(m))
        flush(stdout)
    end
end
