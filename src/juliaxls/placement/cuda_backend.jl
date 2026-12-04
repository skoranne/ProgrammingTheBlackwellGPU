# CUDA backend for PhysicalImplementation (optional; needs a functional CUDA.jl in the session).
#
#   using CUDA
#   include(joinpath(pkgdir_or_repo, "src", "PhysicalImplementation", "gpu", "cuda_backend.jl"))
#
# Registers a GPU Jacobi-preconditioned conjugate gradient for the analytic placer's SPD systems:
# the Bound2Bound matrix is uploaded once per solve as a cuSPARSE CSR matrix and every CG operation
# (SpMV, vector updates, reductions, scalars) stays on the device. `StdCellPlacerConfig(backend=:gpu)` forces it,
# `:auto` uses it for systems with at least `PhysicalImplementation.GPU_PCG_MIN_UNKNOWNS[]` unknowns.

module CudaBackend

using CUDA
using CUDA.CUSPARSE: CuSparseMatrixCSR
using LinearAlgebra
import JuliaXLS.PhysicalImplementation: register_pcg_backend!, _SpdSystem

# All CG scalars (alpha, beta, r'z, p'Ap) live in 1-element device arrays: on-device `sum!` plus
# broadcasting avoids the per-iteration host round-trips of `dot` / `norm`, which dominate the
# iteration cost otherwise. The residual is read back only every `check_every` iterations.
function cuda_pcg!(x::Vector{Float64}, A::_SpdSystem, b::Vector{Float64};
                   tol::Float64=1e-5, maxit::Int=300, check_every::Int=20)
    n = length(x)
    # Off-diagonal part as CSR (1-based, as the cuSPARSE wrappers expect); diagonal kept as a vector
    Ag = CuSparseMatrixCSR(CuVector{Cint}(A.rowptr), CuVector{Cint}(A.col), CuVector{Float64}(A.val), (n, n))
    d = CuVector{Float64}(A.diag)
    xg = CuVector{Float64}(x); bg = CuVector{Float64}(b)
    q = CUDA.zeros(Float64, n); t = CUDA.zeros(Float64, n)
    rz = CUDA.zeros(Float64, 1); rz_new = CUDA.zeros(Float64, 1); pq = CUDA.zeros(Float64, 1)
    alpha = CUDA.zeros(Float64, 1); beta = CUDA.zeros(Float64, 1); acc = CUDA.zeros(Float64, 1)
    host(v) = Array(v)[1]

    mul!(q, Ag, xg); q .+= d .* xg
    r = bg .- q
    z = r ./ d
    p = copy(z)
    t .= bg .* bg; sum!(acc, t)
    thresh = tol * tol * max(host(acc), 1e-60)
    t .= r .* z; sum!(rz, t)
    t .= r .* r; sum!(acc, t)
    if host(acc) > thresh
        for it in 1:maxit
            mul!(q, Ag, p); q .+= d .* p
            t .= p .* q; sum!(pq, t)
            alpha .= rz ./ max.(pq, 1e-300)
            xg .+= alpha .* p
            r .-= alpha .* q
            z .= r ./ d
            t .= r .* z; sum!(rz_new, t)
            beta .= rz_new ./ max.(rz, 1e-300)
            p .= z .+ beta .* p
            rz .= rz_new
            if it % check_every == 0
                t .= r .* r; sum!(acc, t)
                host(acc) <= thresh && break
            end
        end
    end
    copyto!(x, xg)
    CUDA.unsafe_free!(Ag.rowPtr); CUDA.unsafe_free!(Ag.colVal); CUDA.unsafe_free!(Ag.nzVal)
    for v in (d, xg, bg, q, t, r, z, p, rz, rz_new, pq, alpha, beta, acc); CUDA.unsafe_free!(v); end
    return x
end

function __init__()
    CUDA.functional() && register_pcg_backend!(:cuda, cuda_pcg!)
    return
end

end # module CudaBackend
