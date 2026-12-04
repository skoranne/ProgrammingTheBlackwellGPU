# pot3d_cuda.jl -- CUDA.jl backend for pot3d.jl (loaded by `julia pot3d.jl CASE --gpu`).
# Each each3/each1 is one kernel launch running the same per-point function as the CPU path;
# cgdot is CUBLAS ddot.  Long sweeps are launched as one kernel each (no chunking needed on the
# GB10; the K600 is not supported by current CUDA.jl).
using CUDA, LinearAlgebra

struct GPUBackend end

function k_each3(f::F, n1::Int32, n2::Int32, n3::Int32, args...) where {F}
    t = (blockIdx().x - Int32(1)) * blockDim().x + threadIdx().x - Int32(1)   # 0-based linear
    n12 = n1 * n2
    if t < n12 * n3
        k = t ÷ n12; r = t - k * n12; j = r ÷ n1; i = r - j * n1
        f(i + Int32(1), j + Int32(1), k + Int32(1), args...)
    end
    return nothing
end
function k_each1(f::F, n::Int32, args...) where {F}
    i = (blockIdx().x - Int32(1)) * blockDim().x + threadIdx().x
    if i <= n
        f(i, args...)
    end
    return nothing
end

function Pot3D.each3(f::F, ::GPUBackend, n1::Int32, n2::Int32, n3::Int32, args...) where {F}
    n = Int64(n1) * n2 * n3
    @cuda threads = 256 blocks = cld(n, 256) k_each3(f, n1, n2, n3, args...)
    nothing
end
function Pot3D.each1(f::F, ::GPUBackend, n::Int32, args...) where {F}
    @cuda threads = 256 blocks = cld(Int64(n), 256) k_each1(f, n, args...)
    nothing
end
Pot3D.cgdot(::GPUBackend, x::CuArray, y::CuArray, part) = LinearAlgebra.dot(vec(x), vec(y))
Pot3D.devarray(::GPUBackend, a::Array) = CuArray(a)
Pot3D.host(a::CuArray) = Array(a)
Pot3D.synchronize_be(::GPUBackend) = CUDA.synchronize()

gpu_util() = try
    strip(read(`nvidia-smi --query-gpu=utilization.gpu --format=csv,noheader,nounits`, String))
catch
    "na"
end
