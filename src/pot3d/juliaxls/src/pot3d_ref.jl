# pot3d.jl -- Julia port of POT3D's validation solve (predsci/POT3D v4.6.x, src/pot3d.F90).
#
#   julia -t auto pot3d.jl CASE [--gpu] [--prec64] [--fref DIR] [--out DIR] [--reps N]
#
# CASE is tiny|small|medium|large (cases.sh).  What is ported, routine by routine:
#   genmesh (one segment), set_global_mesh, set_local_mesh_*  -> build_mesh
#   set_validation_flux (tilted dipole, DIPOLE_ANGLE = pi/4)  -> validation_flux
#   load_matrix_pot3d_solve, load_preconditioner (ifprec=1)  -> load_matrix!, load_prec!
#   potfld, cgsolve, ernorm, ax, prec_inv, delsq,
#   set_boundary_points, seam_hhh (1 rank), unpack_scalar, cgdot -> potfld!, pcg!, ...
#   getb, magnetic_energy                                     -> magnetic_energy
# The point-Jacobi preconditioner is stored in Float32 exactly as POT3D does (r_typ_pc = REAL32);
# --prec64 keeps it in Float64 (to measure the effect).
#
# Style (bsc_julia/AGENTS.md, "restricted Julia datapath", as examples/pot3d/pot3d_reference.jl):
# explicit Int32 loop indices, @inbounds triple loops, preallocated arrays, scalar per-point bodies
# that are plain top-level functions (no closures), Float64 data.  Every parallel loop is
# `each3(f, backend, n1, n2, n3, args...)`/`each1(...)` with `f(i, j, k, args...)` a per-point
# function: on the CPU each3 is a Threads.@threads loop over k, on the GPU (--gpu, pot3d_cuda.jl)
# it is a CUDA.jl kernel calling the very same f.
module Pot3D
using Printf, LinearAlgebra

const R = Float64

# ---------------------------------------------------------------- cases (= cases.sh)
function case_dims(c::AbstractString)
    c == "tiny"   && return (Int32(18),  Int32(34),  Int32(66))
    c == "small"  && return (Int32(34),  Int32(66),  Int32(130))
    c == "medium" && return (Int32(66),  Int32(130), Int32(258))
    c == "large"  && return (Int32(130), Int32(258), Int32(514))
    error("unknown case $c")
end

# ---------------------------------------------------------------- backends
struct CPU end
"Run f(i,j,k,args...) for i in 1:n1, j in 1:n2, k in 1:n3 (threads over k)."
function each3(f::F, ::CPU, n1::Int32, n2::Int32, n3::Int32, args...) where {F}
    Threads.@threads for k in Int32(1):n3
        @inbounds for j in Int32(1):n2
            for i in Int32(1):n1
                f(i, j, k, args...)
            end
        end
    end
    nothing
end
"Run f(i,args...) for i in 1:n (threads over contiguous chunks)."
function each1(f::F, ::CPU, n::Int32, args...) where {F}
    nt = Int32(Threads.nthreads())
    Threads.@threads for t in Int32(1):nt
        lo = Int32((Int64(t) - 1) * n ÷ nt + 1); hi = Int32(Int64(t) * n ÷ nt)
        @inbounds for i in lo:hi
            f(i, args...)
        end
    end
    nothing
end
"cgdot: fixed per-thread chunks, partial sums added in thread order (deterministic for a given -t)."
function cgdot(::CPU, x::AbstractArray{R}, y::AbstractArray{R}, part::Vector{R})
    n = Int64(length(x)); nt = length(part)
    Threads.@threads for t in 1:nt
        lo = (t - 1) * n ÷ nt + 1; hi = t * n ÷ nt
        s = 0.0
        @inbounds for i in lo:hi
            s += x[i] * y[i]
        end
        part[t] = s
    end
    tot = 0.0
    for t in 1:nt
        tot += part[t]
    end
    tot
end
host(a::Array) = a
devarray(::CPU, a::Array) = a
synchronize_be(::CPU) = nothing

# ---------------------------------------------------------------- mesh (genmesh, one segment)
"genmesh for one segment with end/start spacing ratio `ratio` (POT3D nfilt=0, no shift)."
function genmesh1(nc::Int32, c0::R, c1::R, ratio::R)
    c = zeros(R, nc)
    eps = 1.0e-5
    a = log(ratio) / (1.0 - 0.0)
    dxi = 1.0 / (nc - 1.0)
    c[1] = c0
    for j in Int32(2):Int32(nc - 1)
        xiv = (j - 1) * dxi
        d = xiv - 0.0; d1 = 1.0 - 0.0
        da = a * d; da1 = a * d1
        fac = abs(da1) < eps ? (d * (1.0 + 0.5 * da)) / (d1 * (1.0 + 0.5 * da1)) :
                               (exp(da) - 1.0) / (ratio - 1.0)
        c[j] = c0 + (c1 - c0) * fac
    end
    c[nc] = c1
    c
end

struct Mesh
    nr::Int32; nt::Int32; np::Int32
    r::Vector{R}; dr::Vector{R}; rh::Vector{R}; drh::Vector{R}; r2::Vector{R}; dr_i::Vector{R}
    t::Vector{R}; dt::Vector{R}; th::Vector{R}; dth::Vector{R}; st::Vector{R}; ct::Vector{R}
    sth::Vector{R}; cth::Vector{R}; dt_i::Vector{R}; sth_i::Vector{R}
    p::Vector{R}; dp::Vector{R}; ph::Vector{R}; dph::Vector{R}; sph::Vector{R}; cph::Vector{R}
    dp_i::Vector{R}
    dr1::R; drn::R; r0::R; r1::R
end

"set_global_mesh + set_local_mesh_r/_tp for one MPI rank."
function build_mesh(nr::Int32, nt::Int32, np::Int32; r0=1.0, r1=2.5, drratio=2.5)
    pl = 2.0 * R(pi)
    nrm1 = nr - Int32(1); ntm1 = nt - Int32(1); npm1 = np - Int32(1)
    r = genmesh1(nrm1, r0, r1, drratio)
    rh = zeros(R, nr); drh = zeros(R, nr)
    for i in 2:nrm1
        rh[i] = 0.5 * (r[i] + r[i-1]); drh[i] = r[i] - r[i-1]
    end
    rh[1] = rh[2] - drh[2]; rh[nr] = rh[nrm1] + drh[nrm1]
    drh[1] = drh[2]; drh[nr] = drh[nrm1]
    dr = [rh[i+1] - rh[i] for i in 1:nrm1]
    t = genmesh1(ntm1, 0.0, R(pi), 1.0)
    th = zeros(R, nt); dth = zeros(R, nt)
    for j in 2:ntm1
        th[j] = 0.5 * (t[j] + t[j-1]); dth[j] = t[j] - t[j-1]
    end
    th[1] = th[2] - dth[2]; th[nt] = th[ntm1] + dth[ntm1]
    dth[1] = dth[2]; dth[nt] = dth[ntm1]
    dt = [th[j+1] - th[j] for j in 1:ntm1]
    p = zeros(R, np)
    p[1:npm1] = genmesh1(npm1, 0.0, pl, 1.0)
    p[np] = p[2] + pl
    ph = zeros(R, np); dph = zeros(R, np)
    for k in 2:np
        ph[k] = 0.5 * (p[k] + p[k-1]); dph[k] = p[k] - p[k-1]
    end
    ph[1] = ph[npm1] - pl; dph[1] = dph[npm1]
    dp = zeros(R, np)
    for k in 1:npm1
        dp[k] = ph[k+1] - ph[k]
    end
    dp[np] = dp[2]
    dph[np] = dph[2]; dp[1] = dp[npm1]
    st = sin.(t); ct = cos.(t); sth = sin.(th); cth = cos.(th)
    sph = sin.(ph); cph = cos.(ph)
    sph[1] = sph[npm1]; sph[np] = sph[2]; cph[1] = cph[npm1]; cph[np] = cph[2]
    Mesh(nr, nt, np, r, dr, rh, drh, r .^ 2, 1.0 ./ dr, t, dt, th, dth, st, ct, sth, cth,
         1.0 ./ dt, 1.0 ./ sth, p, dp, ph, dph, sph, cph, 1.0 ./ dp, dr[1], dr[nrm1], r0, r1)
end

"set_validation_flux: tilted-dipole Br at r0 and r1 (only j=2..nt-1, k=2..np-1 are used)."
function validation_flux(m::Mesh; dipole_angle=0.7853981633974483)
    br0 = zeros(R, m.nt, m.np); br1 = zeros(R, m.nt, m.np)
    for k in 1:m.np, j in 1:m.nt
        br0[j, k] = (2.0 / m.r0^3) * (m.cth[j] * cos(dipole_angle) + m.sth[j] * m.cph[k] * sin(dipole_angle))
        br1[j, k] = (2.0 / m.r1^3) * (m.cth[j] * cos(dipole_angle) + m.sth[j] * m.cph[k] * sin(dipole_angle))
    end
    br0, br1
end

# ---------------------------------------------------------------- matrix and preconditioner
"load_matrix_pot3d_solve: a[i-1,j-1,k-1,1:7] = a(i,j,k,1:7) of POT3D."
function load_matrix!(a::Array{R,4}, m::Mesh)
    @inbounds for k in Int32(2):m.np-Int32(1), j in Int32(2):m.nt-Int32(1), i in Int32(2):m.nr-Int32(1)
        a1 = -m.drh[i] * m.dth[j] * m.sth_i[j] * m.dp_i[k-1]
        a2 = -m.drh[i] * m.dph[k] * m.st[j-1] * m.dt_i[j-1]
        a3 = -m.sth[j] * m.dth[j] * m.dph[k] * m.r2[i-1] * m.dr_i[i-1]
        a5 = -m.sth[j] * m.dth[j] * m.dph[k] * m.r2[i] * m.dr_i[i]
        a6 = -m.drh[i] * m.dph[k] * m.st[j] * m.dt_i[j]
        a7 = -m.drh[i] * m.dth[j] * m.sth_i[j] * m.dp_i[k]
        ii = i - 1; jj = j - 1; kk = k - 1
        a[ii, jj, kk, 1] = a1; a[ii, jj, kk, 2] = a2; a[ii, jj, kk, 3] = a3
        a[ii, jj, kk, 5] = a5; a[ii, jj, kk, 6] = a6; a[ii, jj, kk, 7] = a7
        a[ii, jj, kk, 4] = -(a1 + a2 + a3 + a5 + a6 + a7)
    end
    a
end
"load_preconditioner_pot3d_solve, ifprec=1: a_i = real(1/a4, REAL32) (or Float64 with prec64)."
function load_prec!(a_i::Array{R,3}, a::Array{R,4}, prec32::Bool)
    @inbounds for k in axes(a_i, 3), j in axes(a_i, 2), i in axes(a_i, 1)
        v = 1.0 / a[i, j, k, 4]
        a_i[i, j, k] = prec32 ? R(Float32(v)) : v
    end
    a_i
end

# ---------------------------------------------------------------- per-point bodies
# unpack_scalar: s(i,j,k) = x(i,j,k) on the interior
@inline function pt_unpack(i, j, k, s, x)
    @inbounds s[i+1, j+1, k+1] = x[i, j, k]
end
# set_boundary_points, radial part (j=2..nt-1, k=2..np-1)
@inline function pt_radial(_u, j, k, x, vmask, br0, br1, dr1, drn, nr)
    jj = j + Int32(1); kk = k + Int32(1)
    @inbounds x[1, jj, kk] = x[2, jj, kk] - vmask * br0[jj, kk] * dr1
    @inbounds x[nr, jj, kk] = x[nr-1, jj, kk] + vmask * br1[jj, kk] * drn
end
# set_boundary_points, m=0 pole averages: sum0(i), sum1(i), sequential in k
@inline function pt_polesum(i, x, sum0, sum1, dph, pl_i, nt, np)
    s0 = 0.0; s1 = 0.0
    @inbounds for k in Int32(2):np-Int32(1)
        s0 = s0 + x[i, 2, k] * dph[k] * pl_i
        s1 = s1 + x[i, nt-1, k] * dph[k] * pl_i
    end
    @inbounds sum0[i] = s0
    @inbounds sum1[i] = s1
end
@inline function pt_poleset(_u, i, k, x, sum0, sum1, nt)
    kk = k + Int32(1)
    @inbounds x[i, 1, kk] = 2.0 * sum0[i] - x[i, 2, kk]
    @inbounds x[i, nt, kk] = 2.0 * sum1[i] - x[i, nt-1, kk]
end
# seam_hhh on one rank: periodic phi copies
@inline function pt_seam(_u, i, j, x, np)
    @inbounds x[i, j, 1] = x[i, j, np-1]
    @inbounds x[i, j, np] = x[i, j, 2]
end
# delsq: y(i,j,k) = sum_m a(i,j,k,m) * x(neighbour_m), in POT3D's order
@inline function pt_delsq(i, j, k, y, x, a)
    I = i + Int32(1); J = j + Int32(1); K = k + Int32(1)
    @inbounds y[i, j, k] = a[i, j, k, 1] * x[I, J, K-1] + a[i, j, k, 2] * x[I, J-1, K] +
                           a[i, j, k, 3] * x[I-1, J, K] + a[i, j, k, 4] * x[I, J, K] +
                           a[i, j, k, 5] * x[I+1, J, K] + a[i, j, k, 6] * x[I, J+1, K] +
                           a[i, j, k, 7] * x[I, J, K+1]
end
@inline pt_copy(i, y, x) = (@inbounds y[i] = x[i]; nothing)
@inline pt_neg(i, y) = (@inbounds y[i] = -y[i]; nothing)
@inline pt_prec(i, x, a_i) = (@inbounds x[i] = a_i[i] * x[i]; nothing)
@inline function pt_rmap(i, r, p, ap)          # r = r - ap ; p = r
    @inbounds r[i] = r[i] - ap[i]
    @inbounds p[i] = r[i]
end
@inline function pt_update(i, x, r, p, ap, alphai)   # x += alpha p ; r -= alpha ap ; ap = r
    @inbounds x[i] = x[i] + alphai * p[i]
    @inbounds r[i] = r[i] - alphai * ap[i]
    @inbounds ap[i] = r[i]
end
@inline pt_pupdate(i, p, ap, betai) = (@inbounds p[i] = betai * p[i] + ap[i]; nothing)

# ---------------------------------------------------------------- solver state
struct State{A3,A4,A2,A1}
    xax::A3          # x_ax(nr,nt,np), full grid incl. boundaries
    a::A4            # a(nr-2,nt-2,np-2,7)
    a_i::A3          # preconditioner (nr-2,nt-2,np-2)
    br0::A2; br1::A2
    sum0::A1; sum1::A1; dph::A1
    x::A3; r::A3; p::A3; ap::A3
    part::Vector{R}
end

function set_boundary_points!(be, s::State, m::Mesh, vmask::R)
    nr, nt, np = m.nr, m.nt, m.np
    each3(pt_radial, be, Int32(1), nt - Int32(2), np - Int32(2), s.xax, vmask, s.br0, s.br1, m.dr1, m.drn, nr)
    each1(pt_polesum, be, nr, s.xax, s.sum0, s.sum1, s.dph, 1.0 / (2.0 * R(pi)), nt, np)
    each3(pt_poleset, be, Int32(1), nr, np - Int32(2), s.xax, s.sum0, s.sum1, nt)
end
seam!(be, s::State, m::Mesh) = each3(pt_seam, be, Int32(1), m.nr, m.nt, s.xax, m.np)
dsq!(be, y, s::State, m::Mesh) = each3(pt_delsq, be, m.nr - Int32(2), m.nt - Int32(2), m.np - Int32(2), y, s.xax, s.a)

"ax: y = A*x (unpack, homogeneous boundary values, seam, delsq)."
function ax!(be, y, x, s::State, m::Mesh)
    each3(pt_unpack, be, m.nr - Int32(2), m.nt - Int32(2), m.np - Int32(2), s.xax, x)
    set_boundary_points!(be, s, m, 0.0)
    seam!(be, s, m)
    dsq!(be, y, s, m)
end

"cgsolve + ernorm.  Returns (ncg, epsn, history::Vector{(iter,epsn)})."
function pcg!(be, s::State, m::Mesh, N::Int32; epscg=1e-9, ncghist=10, ncgmax=10_000_000)
    x, r, p, ap = s.x, s.r, s.p, s.ap
    hist = Tuple{Int,Float64}[]
    each1(pt_copy, be, N, p, r)
    each1(pt_prec, be, N, p, s.a_i)
    bdotb = cgdot(be, r, p, s.part)
    ax!(be, ap, x, s, m)
    each1(pt_rmap, be, N, r, p, ap)
    each1(pt_prec, be, N, p, s.a_i)
    rdotr = cgdot(be, r, p, s.part)
    ncg = 0
    epsn = sqrt(abs(rdotr / bdotb))
    push!(hist, (0, epsn))
    epsn < epscg && return (ncg, epsn, hist)
    while true
        ncg += 1
        ax!(be, ap, p, s, m)
        pdotap = cgdot(be, p, ap, s.part)
        alphai = rdotr / pdotap
        each1(pt_update, be, N, x, r, p, ap, alphai)
        each1(pt_prec, be, N, ap, s.a_i)
        rdotr_old = rdotr
        rdotr = cgdot(be, r, ap, s.part)
        epssq = rdotr / bdotb
        epsn = sign(epssq) * sqrt(abs(epssq))
        ncg % ncghist == 0 && push!(hist, (ncg, epsn))
        if epsn < epscg
            push!(hist, (ncg, epsn)); break
        end
        ncg >= ncgmax && break
        betai = rdotr / rdotr_old
        each1(pt_pupdate, be, N, p, ap, betai)
    end
    (ncg, epsn, hist)
end

"potfld: rhs from the boundary trick, solve, unpack phi with inhomogeneous boundary values."
function potfld!(be, s::State, m::Mesh, N::Int32; kw...)
    fill!(s.xax, 0.0); fill!(s.x, 0.0)
    set_boundary_points!(be, s, m, 1.0)
    seam!(be, s, m)
    dsq!(be, s.r, s, m)
    each1(pt_neg, be, N, s.r)
    res = pcg!(be, s, m, N; kw...)
    each3(pt_unpack, be, m.nr - Int32(2), m.nt - Int32(2), m.np - Int32(2), s.xax, s.x)
    set_boundary_points!(be, s, m, 1.0)
    seam!(be, s, m)
    synchronize_be(be)
    res
end

"getb + magnetic_energy (host, Float64, sequential in POT3D's loop order)."
function magnetic_energy(phi::Array{R,3}, m::Mesh)
    nr, nt, np = Int(m.nr), Int(m.nt), Int(m.np)
    br = zeros(R, nr - 1, nt, np); bt = zeros(R, nr, nt - 1, np); bp = zeros(R, nr, nt, np - 1)
    for k in 1:np, j in 1:nt, i in 1:nr-1
        br[i, j, k] = (phi[i+1, j, k] - phi[i, j, k]) / m.dr[i]
    end
    for k in 1:np, j in 1:nt-1, i in 1:nr
        bt[i, j, k] = (phi[i, j+1, k] - phi[i, j, k]) / (m.rh[i] * m.dt[j])
    end
    for k in 1:np-1, j in 1:nt, i in 1:nr
        bp[i, j, k] = (phi[i, j, k+1] - phi[i, j, k]) / (m.rh[i] * m.sth[j] * m.dp[k])
    end
    wr = 0.0; wt = 0.0; wp = 0.0
    for k in 2:np-1, j in 2:nt-1, i in 2:nr-1
        dv = m.rh[i]^2 * m.drh[i] * m.dth[j] * m.sth[j] * m.dph[k]
        brav = 0.5 * (br[i, j, k] + br[i-1, j, k])
        btav = 0.5 * (bt[i, j, k] + bt[i, j-1, k])
        bpav = 0.5 * (bp[i, j, k] + bp[i, j, k-1])
        wr += 0.5 * brav^2 * dv; wt += 0.5 * btav^2 * dv; wp += 0.5 * bpav^2 * dv
    end
    (wr, wt, wp, wr + wt + wp)
end

"Analytic validation potential phi(i,j,k) = -(cos(theta)cos(a) + sin(theta)cos(phi)sin(a))/rh^2."
function exact_phi(m::Mesh; dipole_angle=0.7853981633974483)
    [(-1.0 / m.rh[i]^2) * (m.cth[j] * cos(dipole_angle) + m.sth[j] * m.cph[k] * sin(dipole_angle))
     for i in 1:m.nr, j in 1:m.nt, k in 1:m.np]
end

"Read a raw-I/O POT3D 3-D file (fortran/psi_io_raw_tail.f90)."
function read_raw3(path)
    open(path) do io
        nd = read(io, Int32); d = [read(io, Int32) for _ in 1:3]
        a = Array{Float64}(undef, d[1], d[2], d[3]); read!(io, a); a
    end
end

function make_state(be, m::Mesh, prec32::Bool)
    nr, nt, np = m.nr, m.nt, m.np
    n1, n2, n3 = nr - 2, nt - 2, np - 2
    a = zeros(R, n1, n2, n3, 7); load_matrix!(a, m)
    a_i = zeros(R, n1, n2, n3); load_prec!(a_i, a, prec32)
    br0, br1 = validation_flux(m)
    d = x -> devarray(be, x)
    State(d(zeros(R, nr, nt, np)), d(a), d(a_i), d(br0), d(br1), d(zeros(R, nr)), d(zeros(R, nr)),
          d(copy(m.dph)), d(zeros(R, n1, n2, n3)), d(zeros(R, n1, n2, n3)), d(zeros(R, n1, n2, n3)),
          d(zeros(R, n1, n2, n3)), zeros(R, Threads.nthreads()))
end

function main(args)
    case = args[1]
    gpu = "--gpu" in args; prec32 = !("--prec64" in args)
    getopt(k, d) = (i = findfirst(==(k), args); i === nothing ? d : args[i+1])
    fref = getopt("--fref", ""); out = getopt("--out", ""); reps = parse(Int, getopt("--reps", "1"))
    nr, nt, np = case_dims(case)
    m = build_mesh(nr, nt, np)
    N = Int32((nr - 2) * (nt - 2) * (np - 2))
    be = gpu ? Main.GPUBackend() : CPU()
    s = make_state(be, m, prec32)
    best = Inf; res = (0, 0.0, Tuple{Int,Float64}[])
    for rep in 1:reps
        t0 = time_ns()
        res = potfld!(be, s, m, N)
        dt = (time_ns() - t0) / 1e9
        best = min(best, dt)
    end
    ncg, epsn, hist = res
    phi = host(s.xax)
    w = magnetic_energy(phi, m)
    ex = exact_phi(m)
    inner = (2:nr-1, 2:nt-1, 2:np-1)
    err_exact = maximum(abs.(phi[inner...] .- ex[inner...])) / maximum(abs.(ex[inner...]))
    util = gpu ? Main.gpu_util() : "na"
    @printf("julia %s %s threads=%d prec=%s iters=%d resid=%.15e Wr=%.16e Wt=%.16e Wp=%.16e W=%.16e solve_s=%.4f per_iter_ms=%.4f err_vs_exact=%.3e gpu_util=%s reps=%d\n",
            gpu ? "cuda" : "cpu", case, Threads.nthreads(), prec32 ? "f32" : "f64", ncg, epsn,
            w[1], w[2], w[3], w[4], best, 1e3 * best / max(ncg, 1), err_exact, util, reps)
    if !isempty(fref)
        pf = read_raw3(joinpath(fref, "phi_solved.h5"))
        d = maximum(abs.(phi[inner...] .- pf[inner...])) / maximum(abs.(pf[inner...]))
        fl = readlines(joinpath(fref, "pot3d.out"))
        fh = Tuple{Int,Float64}[]
        for l in fl
            mm = match(r"^\s*Iteration:\s+(\d+)\s+Residual:\s+(\S+)", l)
            mm === nothing || push!(fh, (parse(Int, mm[1]), parse(Float64, replace(mm[2], "D" => "E"))))
        end
        fd = Dict(fh)
        rel = [abs(e - fd[i]) / abs(fd[i]) for (i, e) in hist if haskey(fd, i)]
        @printf("compare_fortran %s max_rel_phi=%.3e history_points=%d max_rel_resid_hist=%.3e fortran_iters=%d\n",
                case, d, length(rel), isempty(rel) ? NaN : maximum(rel), isempty(fh) ? -1 : fh[end][1])
    end
    if !isempty(out)
        mkpath(out)
        open(joinpath(out, "julia_hist_$(case).txt"), "w") do io
            for (i, e) in hist
                @printf(io, "Iteration: %8d   Residual: %23.15e\n", i, e)
            end
        end
    end
    nothing
end
end # module

if abspath(PROGRAM_FILE) == @__FILE__
    if "--gpu" in ARGS
        using CUDA
        include(joinpath(@__DIR__, "pot3d_cuda.jl"))
    end
    Pot3D.main(ARGS)
end
