# pot3d_nesljl.jl -- the PCG core of pot3d.nesl written with the Julia `@nesl` macro (nesljl/).
#   julia -t 8 pot3d_nesljl.jl CASE [--fref FORTRAN_RUN_DIR] [--reps N]
# Mesh, matrix, preconditioner and the final energy diagnostic come from pot3d.jl (module Pot3D);
# the solve itself (stencil with pole sums, dot products, vector updates) is flattened @nesl
# comprehensions in exactly the formulation of pot3d.nesl: 6 gathers p[nb] of neighbour indices
# (radial boundary -> self, phi seam -> wrap, pole -> S[sidx] + (-1)*p[self]), nested
# comprehensions for the m=0 pole sums, and strict left-fold dot products (foldl).
push!(LOAD_PATH, joinpath(@__DIR__, "..", "..", "nesljl", "src"))
include(joinpath(@__DIR__, "pot3d.jl"))
using .Pot3D, Nesl, Printf

"Neighbour/pole tables of pot3d.nesl, 1-based."
function tables(m)
    n1, n2, n3 = Int(m.nr) - 2, Int(m.nt) - 2, Int(m.np) - 2
    n12 = n1 * n2; N = n12 * n3
    nb = [zeros(Int32, N) for _ in 1:6]           # k-1, j-1, i-1, i+1, j+1, k+1
    sg2 = ones(Float64, N); sg6 = ones(Float64, N); si2 = ones(Int32, N); si6 = ones(Int32, N)
    for k in 1:n3, j in 1:n2, i in 1:n1
        q = i + n1 * (j - 1) + n12 * (k - 1)
        nb[1][q] = k == 1 ? q + n12 * (n3 - 1) : q - n12
        nb[6][q] = k == n3 ? q - n12 * (n3 - 1) : q + n12
        nb[3][q] = i == 1 ? q : q - 1
        nb[4][q] = i == n1 ? q : q + 1
        nb[2][q] = j == 1 ? q : q - n1
        nb[5][q] = j == n2 ? q : q + n1
        if j == 1;  sg2[q] = -1.0; si2[q] = 1 + i;      end   # S = [0; 2*sum0; 2*sum1]
        if j == n2; sg6[q] = -1.0; si6[q] = 1 + n1 + i; end
    end
    rows0 = [Int32[i + n12 * (k - 1) for k in 1:n3] for i in 1:n1]
    rows1 = [Int32[i + n1 * (n2 - 1) + n12 * (k - 1) for k in 1:n3] for i in 1:n1]
    drows = [m.dph[2:end-1] for _ in 1:n1]
    nb, sg2, sg6, si2, si6, rows0, rows1, drows
end

function ax_nesl(p, c, nb, sg2, sg6, si2, si6, rows0, rows1, drows, pl_i)
    s0 = @nesl [sum([(p[q] * d) * pl_i for (q, d) in zip(r, dr)]) for (r, dr) in zip(rows0, drows)]
    s1 = @nesl [sum([(p[q] * d) * pl_i for (q, d) in zip(r, dr)]) for (r, dr) in zip(rows1, drows)]
    S = vcat(0.0, 2.0 .* s0, 2.0 .* s1)
    c1, c2, c3, c4, c5, c6, c7 = c
    n1, n2, n3, n5, n6, n7 = nb
    @nesl [a1 * p[k1] + a2 * (S[i2] + g2 * p[k2]) + a3 * p[k3] + a4 * v4 + a5 * p[k5] +
           a6 * (S[i6] + g6 * p[k6]) + a7 * p[k7]
           for (a1, k1, a2, i2, g2, k2, a3, k3, a4, v4, a5, k5, a6, i6, g6, k6, a7, k7) in
               zip(c1, n1, c2, si2, sg2, n2, c3, n3, c4, p, c5, n5, c6, si6, sg6, n6, c7, n7)]
end

function solve(m, a, ai, br0, br1; epscg=1e-9, ncghist=10)
    n1 = Int(m.nr) - 2
    c = ntuple(i -> vec(a[:, :, :, i]), 7)
    nb, sg2, sg6, si2, si6, rows0, rows1, drows = tables(m)
    pl_i = 1.0 / (2.0 * pi)
    # rhs: minus the boundary-trick product (only the i=2 and i=nr-1 taps see boundary values)
    N = length(ai); rhs = zeros(N)
    for q in 1:N
        i = (q - 1) % n1 + 2; jk = (q - 1) ÷ n1; j = jk % (Int(m.nt) - 2) + 2; k = jk ÷ (Int(m.nt) - 2) + 2
        b3 = i == 2 ? 0.0 - br0[j, k] * m.dr1 : 0.0
        b5 = i == m.nr - 1 ? br1[j, k] * m.drn : 0.0
        rhs[q] = 0.0 - (c[3][q] * b3 + c[5][q] * b5)
    end
    hist = [(0, 1.0)]
    z = @nesl [w * u for (w, u) in zip(ai, rhs)]
    bdotb = foldl(+, @nesl [u * v for (u, v) in zip(rhs, z)])
    x = zeros(N); r = rhs; p = z; rdotr = bdotb; ncg = 0; epsn = 1.0
    while true
        ap = ax_nesl(p, c, nb, sg2, sg6, si2, si6, rows0, rows1, drows, pl_i)
        pdotap = foldl(+, @nesl [u * v for (u, v) in zip(p, ap)])
        alphai = rdotr / pdotap
        x = @nesl [u + alphai * v for (u, v) in zip(x, p)]
        r = @nesl [u - alphai * v for (u, v) in zip(r, ap)]
        z = @nesl [w * u for (w, u) in zip(ai, r)]
        rdotr2 = foldl(+, @nesl [u * v for (u, v) in zip(r, z)])
        epsn = sqrt(abs(rdotr2 / bdotb)); ncg += 1
        ncg % ncghist == 0 && push!(hist, (ncg, epsn))
        epsn < epscg && (push!(hist, (ncg, epsn)); break)
        beta = rdotr2 / rdotr; rdotr = rdotr2
        p = @nesl [beta * u + v for (u, v) in zip(p, z)]
    end
    x, ncg, epsn, hist
end

function main(args)
    case = args[1]
    getopt(k, d) = (i = findfirst(==(k), args); i === nothing ? d : args[i+1])
    reps = parse(Int, getopt("--reps", "1")); fref = getopt("--fref", "")
    m = Pot3D.build_mesh(Pot3D.case_dims(case)...)
    n1, n2, n3 = m.nr - Int32(2), m.nt - Int32(2), m.np - Int32(2)
    a = zeros(n1, n2, n3, 7); Pot3D.load_matrix!(a, m)
    ai3 = zeros(n1, n2, n3); Pot3D.load_prec!(ai3, a, true)
    br0, br1 = Pot3D.validation_flux(m)
    best = Inf; res = nothing
    for _ in 1:reps
        t = @elapsed res = solve(m, a, vec(ai3), br0, br1)
        best = min(best, t)
    end
    x, ncg, epsn, hist = res
    s = Pot3D.make_state(Pot3D.CPU(), m, true)          # boundary fill + energies from pot3d.jl
    copyto!(s.x, x)
    be = Pot3D.CPU()
    Pot3D.each3(Pot3D.pt_unpack, be, n1, n2, n3, s.xax, s.x)
    Pot3D.set_boundary_points!(be, s, m, 1.0); Pot3D.seam!(be, s, m)
    w = Pot3D.magnetic_energy(s.xax, m)
    @printf("nesljl cpu %s threads=%d iters=%d resid=%.15e Wr=%.16e Wt=%.16e Wp=%.16e W=%.16e solve_s=%.4f per_iter_ms=%.4f reps=%d\n",
            case, Threads.nthreads(), ncg, epsn, w..., best, 1e3 * best / ncg, reps)
    if !isempty(fref)
        fh = Dict{Int,Float64}()
        for l in eachline(joinpath(fref, "pot3d.out"))
            mm = match(r"^\s*Iteration:\s+(\d+)\s+Residual:\s+(\S+)", l)
            mm === nothing || (fh[parse(Int, mm[1])] = parse(Float64, mm[2]))
        end
        rel = [abs(e - fh[i]) / fh[i] for (i, e) in hist if haskey(fh, i)]
        @printf("compare_fortran nesljl %s history_points=%d max_rel_resid_hist=%.3e\n", case, length(rel), maximum(rel))
    end
end
main(ARGS)
