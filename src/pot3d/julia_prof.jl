# julia_prof.jl CASE [--gpu] -- per-kernel times of one PCG iteration of pot3d.jl (50 repeats each).
include(joinpath(@__DIR__, "pot3d.jl"))
if "--gpu" in ARGS
    using CUDA
    include(joinpath(@__DIR__, "pot3d_cuda.jl"))
end
using .Pot3D
function prof(case, gpu)
    m = Pot3D.build_mesh(Pot3D.case_dims(case)...)
    be = gpu ? GPUBackend() : Pot3D.CPU(); s = Pot3D.make_state(be, m, true)
    N = Int32((m.nr - 2) * (m.nt - 2) * (m.np - 2))
    n1, n2, n3 = m.nr - Int32(2), m.nt - Int32(2), m.np - Int32(2)
    ops = [("ax (total)", () -> Pot3D.ax!(be, s.ap, s.p, s, m)),
           ("unpack", () -> Pot3D.each3(Pot3D.pt_unpack, be, n1, n2, n3, s.xax, s.x)),
           ("set_boundary", () -> Pot3D.set_boundary_points!(be, s, m, 0.0)),
           ("seam", () -> Pot3D.seam!(be, s, m)),
           ("delsq", () -> Pot3D.dsq!(be, s.ap, s, m)),
           ("cgdot", () -> Pot3D.cgdot(be, s.r, s.p, s.part)),
           ("x/r update", () -> Pot3D.each1(Pot3D.pt_update, be, N, s.x, s.r, s.p, s.ap, 0.5)),
           ("prec", () -> Pot3D.each1(Pot3D.pt_prec, be, N, s.ap, s.a_i))]
    for (name, f) in ops
        f(); Pot3D.synchronize_be(be)
        t = @elapsed (for _ in 1:50; f(); end; Pot3D.synchronize_be(be))
        println(rpad(name, 14), round(1e3 * t / 50, digits=4), " ms")
    end
end
prof(ARGS[1], "--gpu" in ARGS)
