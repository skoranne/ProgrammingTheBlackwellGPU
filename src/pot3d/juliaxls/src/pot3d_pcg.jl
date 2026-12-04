# POT3D preconditioned conjugate gradient (predsci/POT3D v4.6.x src/pot3d.F90: cgsolve, ax, delsq,
# set_boundary_points, seam_hhh, prec_inv, cgdot) as ordinary Julia for JuliaXLS sequential HLS.
#
# The arithmetic is IEEE binary64 in the operation order of workloads/pot3d/pot3d.jl run with one
# thread, so the machine is bit-identical to the Julia port (which follows the Fortran's order).
# The HLS front end has integers only: every Float64 is its bit pattern in a UInt64 and every
# operation a call of softf64.jl (`z = f64_mul(a, b)`).  f64_add, f64_mul and f64_div are synthesised
# once each as blocks (shared units called through start / done, like an FPU); a - b is a + (-b).
# Every array is a parameter, i.e. a one-port memory outside the machine; grids are flat and
# column-major (i fastest), loop indices 0-based and +1 at each access.
#
#   xax  (nr*nt*np)       work grid incl. boundary cells (x_ax of POT3D)
#   a    (n1*n2*n3*7)     7-point operator, n1 = nr-2, n2 = nt-2, n3 = np-2 (a(i,j,k,1:7))
#   ai   (n1*n2*n3)       point-Jacobi preconditioner 1/a4 (rounded to Float32, as POT3D stores it)
#   x, r, p, ap (N)       PCG vectors; r holds the right-hand side on entry, x the start vector
#   br0, br1 (nt*np)      radial boundary flux at r0 / r1 (vmask = 0 inside ax: x(1) = x(2) - 0*br0*dr1)
#   dph  (np)             azimuthal cell widths (pole averages)
#
# Returns (iterations, epssq) with epssq = rdotr / bdotb of the last iteration.  The stopping test is
# epssq < eps2 with eps2 = epscg^2 (POT3D compares sign(epssq)*sqrt(|epssq|) with epscg; the two
# agree except within one rounding of the threshold).

"0-based flat index of (i, j, k) in an n1 x n2 x n3 grid."
g3(i, j, k, n1, n2) = i + n1 * (j + n2 * k)

"sum(x[1:n] .* y[1:n]), left to right (cgdot with one partial sum)."
function pdot(x, y, n::UInt32)
    acc::UInt64 = 0
    i::UInt32 = 0
    while i != n
        pr = f64_mul(x[Int(i) + 1], y[Int(i) + 1])
        acc = f64_add(acc, pr)
        i += 1
    end
    return acc
end

"set_boundary_points: radial cells from the flux (scaled by vmask), then the m = 0 pole averages."
function boundary(xax, br0, br1, dph, nr::UInt32, nt::UInt32, np::UInt32, vmask::UInt64, dr1::UInt64, drn::UInt64, pl_i::UInt64)
    k::UInt32 = 1
    while k != np - UInt32(1)
        j::UInt32 = 1
        while j != nt - UInt32(1)
            b = Int(j + nt * k) + 1
            t0 = f64_mul(vmask, br0[b])
            t0 = f64_mul(t0, dr1)
            v0n = f64_neg(t0)
            v0 = f64_add(xax[Int(g3(UInt32(1), j, k, nr, nt)) + 1], v0n)
            xax[Int(g3(UInt32(0), j, k, nr, nt)) + 1] = v0
            t1 = f64_mul(vmask, br1[b])
            t1 = f64_mul(t1, drn)
            v1 = f64_add(xax[Int(g3(nr - UInt32(2), j, k, nr, nt)) + 1], t1)
            xax[Int(g3(nr - UInt32(1), j, k, nr, nt)) + 1] = v1
            j += 1
        end
        k += 1
    end
    i::UInt32 = 0
    while i != nr
        s0::UInt64 = 0
        s1::UInt64 = 0
        k2::UInt32 = 1
        while k2 != np - UInt32(1)
            d = dph[Int(k2) + 1]
            u0 = f64_mul(xax[Int(g3(i, UInt32(1), k2, nr, nt)) + 1], d)
            u0 = f64_mul(u0, pl_i)
            s0 = f64_add(s0, u0)
            u1 = f64_mul(xax[Int(g3(i, nt - UInt32(2), k2, nr, nt)) + 1], d)
            u1 = f64_mul(u1, pl_i)
            s1 = f64_add(s1, u1)
            k2 += 1
        end
        w0 = f64_mul(0x4000000000000000, s0)               # 2.0 * sum
        w1 = f64_mul(0x4000000000000000, s1)
        k3::UInt32 = 1
        while k3 != np - UInt32(1)
            e0 = xax[Int(g3(i, UInt32(1), k3, nr, nt)) + 1]
            q0n = f64_neg(e0)
            q0 = f64_add(w0, q0n)
            xax[Int(g3(i, UInt32(0), k3, nr, nt)) + 1] = q0
            e1 = xax[Int(g3(i, nt - UInt32(2), k3, nr, nt)) + 1]
            q1n = f64_neg(e1)
            q1 = f64_add(w1, q1n)
            xax[Int(g3(i, nt - UInt32(1), k3, nr, nt)) + 1] = q1
            k3 += 1
        end
        i += 1
    end
    return nothing
end

"seam_hhh on one rank: periodic copies in phi."
function seam(xax, nr::UInt32, nt::UInt32, np::UInt32)
    j::UInt32 = 0
    while j != nt
        i::UInt32 = 0
        while i != nr
            xax[Int(g3(i, j, UInt32(0), nr, nt)) + 1] = xax[Int(g3(i, j, np - UInt32(2), nr, nt)) + 1]
            xax[Int(g3(i, j, np - UInt32(1), nr, nt)) + 1] = xax[Int(g3(i, j, UInt32(1), nr, nt)) + 1]
            i += 1
        end
        j += 1
    end
    return nothing
end

"ax: y = A x (unpack_scalar, homogeneous boundary values, seam, delsq)."
function ax(y, x, xax, a, br0, br1, dph, nr::UInt32, nt::UInt32, np::UInt32, dr1::UInt64, drn::UInt64, pl_i::UInt64)
    n1 = nr - UInt32(2); n2 = nt - UInt32(2); n3 = np - UInt32(2)
    k::UInt32 = 0
    while k != n3
        j::UInt32 = 0
        while j != n2
            i::UInt32 = 0
            while i != n1
                xax[Int(g3(i + UInt32(1), j + UInt32(1), k + UInt32(1), nr, nt)) + 1] = x[Int(g3(i, j, k, n1, n2)) + 1]
                i += 1
            end
            j += 1
        end
        k += 1
    end
    boundary(xax, br0, br1, dph, nr, nt, np, UInt64(0), dr1, drn, pl_i)
    seam(xax, nr, nt, np)
    nn = n1 * n2 * n3
    kd::UInt32 = 0
    while kd != n3
        jd::UInt32 = 0
        while jd != n2
            id::UInt32 = 0
            while id != n1
                c = g3(id, jd, kd, n1, n2)
                I = id + UInt32(1); J = jd + UInt32(1); K = kd + UInt32(1)
                s = f64_mul(a[Int(c) + 1], xax[Int(g3(I, J, K - UInt32(1), nr, nt)) + 1])
                t = f64_mul(a[Int(c + nn) + 1], xax[Int(g3(I, J - UInt32(1), K, nr, nt)) + 1])
                s = f64_add(s, t)
                t = f64_mul(a[Int(c + UInt32(2) * nn) + 1], xax[Int(g3(I - UInt32(1), J, K, nr, nt)) + 1])
                s = f64_add(s, t)
                t = f64_mul(a[Int(c + UInt32(3) * nn) + 1], xax[Int(g3(I, J, K, nr, nt)) + 1])
                s = f64_add(s, t)
                t = f64_mul(a[Int(c + UInt32(4) * nn) + 1], xax[Int(g3(I + UInt32(1), J, K, nr, nt)) + 1])
                s = f64_add(s, t)
                t = f64_mul(a[Int(c + UInt32(5) * nn) + 1], xax[Int(g3(I, J + UInt32(1), K, nr, nt)) + 1])
                s = f64_add(s, t)
                t = f64_mul(a[Int(c + UInt32(6) * nn) + 1], xax[Int(g3(I, J, K + UInt32(1), nr, nt)) + 1])
                s = f64_add(s, t)
                y[Int(c) + 1] = s
                id += 1
            end
            jd += 1
        end
        kd += 1
    end
    return nothing
end

"cgsolve: point-Jacobi PCG on A x = r.  Top of the design."
function pot3d_pcg(xax::Vector{UInt64}, a::Vector{UInt64}, ai::Vector{UInt64}, x::Vector{UInt64}, r::Vector{UInt64},
                   p::Vector{UInt64}, ap::Vector{UInt64}, br0::Vector{UInt64}, br1::Vector{UInt64}, dph::Vector{UInt64},
                   nr::UInt32, nt::UInt32, np::UInt32, dr1::UInt64, drn::UInt64, pl_i::UInt64, eps2::UInt64, ncgmax::UInt32)
    n = (nr - UInt32(2)) * (nt - UInt32(2)) * (np - UInt32(2))
    i::UInt32 = 0
    while i != n                                       # p = M^-1 r
        pv = f64_mul(ai[Int(i) + 1], r[Int(i) + 1])
        p[Int(i) + 1] = pv
        i += 1
    end
    bdotb = pdot(r, p, n)
    ax(ap, x, xax, a, br0, br1, dph, nr, nt, np, dr1, drn, pl_i)
    i = 0
    while i != n                                       # r = r - A x ; p = M^-1 r
        rvn = f64_neg(ap[Int(i) + 1])
        rv = f64_add(r[Int(i) + 1], rvn)
        r[Int(i) + 1] = rv
        pv = f64_mul(ai[Int(i) + 1], rv)
        p[Int(i) + 1] = pv
        i += 1
    end
    rdotr = pdot(r, p, n)
    ncg::UInt32 = 0
    epssq = f64_div(rdotr, bdotb)
    ae = f64_abs(epssq)
    done = f64_lt(ae, eps2)
    while !done
        ncg += 1
        ax(ap, p, xax, a, br0, br1, dph, nr, nt, np, dr1, drn, pl_i)
        pdotap = pdot(p, ap, n)
        alphai = f64_div(rdotr, pdotap)
        i = 0
        while i != n                                   # x += alpha p ; r -= alpha ap ; ap = M^-1 r
            u = f64_mul(alphai, p[Int(i) + 1])
            xv = f64_add(x[Int(i) + 1], u)
            x[Int(i) + 1] = xv
            u = f64_mul(alphai, ap[Int(i) + 1])
            rvn = f64_neg(u)
            rv = f64_add(r[Int(i) + 1], rvn)
            r[Int(i) + 1] = rv
            zv = f64_mul(ai[Int(i) + 1], rv)
            ap[Int(i) + 1] = zv
            i += 1
        end
        rdotr_old = rdotr
        rdotr = pdot(r, ap, n)
        epssq = f64_div(rdotr, bdotb)
        conv = f64_lt(epssq, eps2)
        if conv | (ncg >= ncgmax)
            done = true
        else
            betai = f64_div(rdotr, rdotr_old)
            i = 0
            while i != n                               # p = beta p + M^-1 r
                u = f64_mul(betai, p[Int(i) + 1])
                pv = f64_add(u, ap[Int(i) + 1])
                p[Int(i) + 1] = pv
                i += 1
            end
        end
    end
    return (ncg, epssq)
end
