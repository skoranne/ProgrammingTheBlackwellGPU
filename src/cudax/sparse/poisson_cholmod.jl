# poisson_cholmod.jl: CPU direct baseline for Section cudax:sec:sparse. The same 7-point
# Poisson matrix and right-hand side as poisson.h, factored by CHOLMOD (SuiteSparse,
# supernodal, through Julia's SparseArrays; dense kernels in Julia's OpenBLAS).
# usage: julia --project=~/cudax_bench/julia poisson_cholmod.jl <g> <rounds> <blas threads>
using SparseArrays, LinearAlgebra, Printf

function poisson3d(g)
    n = g^3; I = Int[]; J = Int[]; V = Float64[]
    id(i, j, k) = (k * g + j) * g + i + 1
    for k in 0:g-1, j in 0:g-1, i in 0:g-1
        r = id(i, j, k)
        push!(I, r); push!(J, r); push!(V, 6.0)
        for (di, dj, dk) in ((1,0,0), (-1,0,0), (0,1,0), (0,-1,0), (0,0,1), (0,0,-1))
            ii, jj, kk = i + di, j + dj, k + dk
            if 0 <= ii < g && 0 <= jj < g && 0 <= kk < g
                push!(I, r); push!(J, id(ii, jj, kk)); push!(V, -1.0)
            end
        end
    end
    sparse(I, J, V, n, n)
end

g = parse(Int, ARGS[1]); rounds = parse(Int, ARGS[2]); nt = parse(Int, ARGS[3])
BLAS.set_num_threads(nt)
A = poisson3d(g); n = size(A, 1)
r0 = 0:n-1
xt = sin.(0.001 .* r0) .+ 0.1 .* ((UInt64.(r0) .* 2654435761) .% (UInt64(1) << 32) .% 1000) ./ 1000.0
b = A * xt
@printf("problem g=%d n=%d nnz=%d blas_threads=%d %s\n", g, n, nnz(A), nt, BLAS.get_config())
tf = Float64[]; tn = Float64[]; ts = Float64[]; tt = Float64[]
for r in 1:rounds
    t0 = time(); F = cholesky(A; check = true); t1 = time()   # analysis (ordering, symbolic) + numeric
    cholesky!(F, A); t2 = time()                              # numeric only, symbolic reused
    x = F \ b; t3 = time()
    global relres = norm(b - A * x) / norm(b); global relerr = norm(x - xt) / norm(xt)
    global lnnz = nnz(sparse(F.L))
    @printf("round %d analysis+factor %.4f refactor %.4f solve %.4f s L_nnz %d relres %.2e relerr %.2e\n",
            r, t1 - t0, t2 - t1, t3 - t2, lnnz, relres, relerr)
    push!(tf, t1 - t0); push!(tn, t2 - t1); push!(ts, t3 - t2); push!(tt, t1 - t0 + t3 - t2)
end
med(v) = sort(v)[div(length(v), 2) + 1]
@printf("SUMMARY solver=cholmod threads=%d g=%d n=%d nnz=%d fact_min %.4f refact_min %.4f solve_min %.4f total_min %.4f total_med %.4f L_nnz %d relres %.2e relerr %.2e\n",
        nt, g, n, nnz(A), minimum(tf), minimum(tn), minimum(ts), minimum(tt), med(tt), lnnz, relres, relerr)
