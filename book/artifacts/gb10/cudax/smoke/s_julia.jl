# Julia CUDA-X wrappers (project ~/cudax_bench/julia, Julia 1.13): julia --project=~/cudax_bench/julia s_julia.jl
using CUDA, LinearAlgebra, SparseArrays
using JuMP, cuOpt   # cuOpt.jl 0.5 needs LD_LIBRARY_PATH to libcuopt_mathopt (cudax env, cuOpt 26.10 cu13)
pr(n, ok, v, d) = println(rpad(n, 14), ok ? "PASS " : "FAIL ", v, " ", d)
pr("CUDA.jl", true, pkgversion(CUDA), "runtime $(CUDA.runtime_version()) driver $(CUDA.driver_version()) $(CUDA.name(device()))")
macro t(name, ex) :(try; $(esc(ex)); catch e; pr($name, false, "-", sprint(showerror, e)[1:min(end, 140)]); end) end
libv(m) = try m.version() catch; "?" end
@t "CUBLAS" (a = CUDA.rand(Float32, 32, 32); b = CUDA.rand(Float32, 32, 32); pr("CUBLAS", Array(a*b) ≈ Array(a)*Array(b), libv(CUDA.CUBLAS), "sgemm 32^3"))
@t "CUFFT" (x = CUDA.rand(ComplexF32, 1024); pr("CUFFT", abs(Array(CUDA.CUFFT.fft(x))[1] - sum(Array(x))) < 1e-2, libv(CUDA.CUFFT), "fft 1024"))
@t "CURAND" (u = Array(CUDA.rand(Float32, 1024)); pr("CURAND", abs(sum(u)/1024 - 0.5) < 0.05, libv(CUDA.CURAND), "CUDA.rand uniform 1024 (native RNG; CURAND for randn!)"))
@t "CUSOLVER" (m = CUDA.rand(Float64, 32, 32) + 32I; pr("CUSOLVER", norm(Array(m * inv(m)) - I) < 1e-10, libv(CUDA.CUSOLVER), "getrf/getri 32x32"))
@t "CUSPARSE" (S = CUDA.CUSPARSE.CuSparseMatrixCSR(sprand(1024, 1024, 0.01) + I); v = CUDA.rand(1024); pr("CUSPARSE", Array(S*v) ≈ SparseMatrixCSC(S)*Array(v), libv(CUDA.CUSPARSE), "SpMV 1024"))
try
    @eval using cuTENSOR; A = CUDA.rand(Float32, 8, 16); B = CUDA.rand(Float32, 16, 4); C = CUDA.zeros(Float32, 8, 4)
    cuTENSOR.contract!(1f0, A, ['i','j'], cuTENSOR.CUTENSOR_OP_IDENTITY, B, ['j','k'], cuTENSOR.CUTENSOR_OP_IDENTITY, 0f0, C, ['i','k'], cuTENSOR.CUTENSOR_OP_IDENTITY, cuTENSOR.CUTENSOR_OP_IDENTITY)
    pr("cuTENSOR.jl", Array(C) ≈ Array(A)*Array(B), pkgversion(cuTENSOR), "lib $(cuTENSOR.version()) contraction ij,jk->ik")
catch e; pr("cuTENSOR.jl", false, "-", sprint(showerror, e)[1:min(end, 120)]); end
try
    @eval using cuDNN; pr("cuDNN.jl", cuDNN.version() > v"9", pkgversion(cuDNN), "lib $(cuDNN.version()) handle $(cuDNN.handle() !== nothing)")
catch e; pr("cuDNN.jl", false, "-", sprint(showerror, e)[1:min(end, 120)]); end
try
    @eval using CUDSS; n = 1024; T = spdiagm(-1 => -ones(n-1), 0 => 4ones(n), 1 => -ones(n-1)); Ad = CUDA.CUSPARSE.CuSparseMatrixCSR(T); bd = CUDA.ones(Float64, n); xd = similar(bd)
    s = CudssSolver(Ad, "SPD", 'F'); cudss("analysis", s, xd, bd); cudss("factorization", s, xd, bd); cudss("solve", s, xd, bd)
    pr("CUDSS.jl", norm(T*Array(xd) - ones(n)) < 1e-10, pkgversion(CUDSS), "lib $(CUDSS.version()) tridiag n=1024")
catch e; pr("CUDSS.jl", false, "-", sprint(showerror, e)[1:min(end, 160)]); end
try
    @eval using AMGX; AMGX.initialize(); c = AMGX.Config(Dict("monitor_residual" => 1, "max_iters" => 100, "store_res_history" => 1, "tolerance" => 1e-10))
    r = AMGX.Resources(c); M = AMGX.AMGXMatrix(r, AMGX.dDDI); vv = AMGX.AMGXVector(r, AMGX.dDDI); xx = AMGX.AMGXVector(r, AMGX.dDDI); sol = AMGX.Solver(r, AMGX.dDDI, c)
    n = 1024; T = spdiagm(-1 => -ones(n-1), 0 => 4ones(n), 1 => -ones(n-1)); Tt = SparseMatrixCSC(transpose(T))
    AMGX.upload!(M, Int32.(Tt.colptr .- 1), Int32.(Tt.rowval .- 1), Tt.nzval); AMGX.upload!(vv, ones(n)); AMGX.set_zero!(xx, n)
    AMGX.setup!(sol, M); AMGX.solve!(xx, sol, vv); y = Vector(xx)
    pr("AMGX.jl", norm(T*y - ones(n)) < 1e-6, pkgversion(AMGX), "AMGX_jll tridiag n=1024 residual $(norm(T*y - ones(n)))")
catch e; pr("AMGX.jl", false, "-", sprint(showerror, e)[1:min(end, 160)]); end
try
    @eval using cuStateVec; sv = cuStateVec.CuStateVec(ComplexF32, 10); cuStateVec.applyMatrix!(sv, CuMatrix{ComplexF32}([1 1; 1 -1] ./ sqrt(2f0)), false, Int32[0], Int32[])
    p = abs2.(Array(sv.data)[1:2]); pr("cuStateVec.jl", all(abs.(p .- 0.5) .< 1e-5), pkgversion(cuStateVec), "lib $(cuStateVec.version()) H on 10 qubits")
catch e; pr("cuStateVec.jl", false, "-", sprint(showerror, e)[1:min(end, 160)]); end
try
    @eval using cuTensorNet; pr("cuTensorNet.jl", cuTensorNet.version() >= v"2", pkgversion(cuTensorNet), "lib $(cuTensorNet.version()) loaded")
catch e; pr("cuTensorNet.jl", false, "-", sprint(showerror, e)[1:min(end, 160)]); end
try
    md = Model(cuOpt.Optimizer); set_silent(md); @variable(md, xx >= 0); @variable(md, yy >= 0)
    @constraint(md, xx + 2yy <= 4); @constraint(md, 3xx + yy <= 6); @objective(md, Max, xx + yy); optimize!(md)
    pr("cuOpt.jl", abs(objective_value(md) - 2.8) < 1e-4, pkgversion(cuOpt), "JuMP LP obj $(objective_value(md))")
catch e; pr("cuOpt.jl", false, "-", sprint(showerror, e)[1:min(end, 160)]); end
