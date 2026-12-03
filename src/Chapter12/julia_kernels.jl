# julia_kernels.jl : array programming and a hand-written kernel with CUDA.jl.
# Runs unchanged on CUDA.jl 3.13 (Jetson TX2, Julia 1.8) and CUDA.jl 5.x (GB10).
using CUDA, Printf

best(f, reps) = minimum(CUDA.@elapsed(f()) for _ in 1:reps)

# pi : map-reduce over a device array, 2^26 points, Float64
n = 1 << 26
h = 1.0 / n
x = CUDA.zeros(Float64, n)
x .= (CuArray(Float64.(0:n-1)) .+ 0.5) .* h
f_pi() = mapreduce(v -> 4.0 / (1.0 + v * v), +, x) * h
f_pi()
@printf("RESULT kernel=jl_pi seconds=%.6f check=%.15e\n", best(f_pi, 5), f_pi())
x = nothing; GC.gc(); CUDA.reclaim()

# triad : broadcast, 2^24 Float64
m = 1 << 24
b = CUDA.fill(1.0, m); c = CUDA.fill(2.0, m); a = CUDA.zeros(Float64, m)
f_triad() = (a .= b .+ 3.0 .* c; nothing)
f_triad()
@printf("RESULT kernel=jl_triad seconds=%.6f check=%.15e\n", best(f_triad, 5), Array(a)[m ÷ 2])

# the same triad as an explicit kernel
function triad_kernel!(a, b, c, s)
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if i <= length(a)
        @inbounds a[i] = b[i] + s * c[i]
    end
    return nothing
end
f_kern() = (@cuda threads=256 blocks=cld(m, 256) triad_kernel!(a, b, c, 3.0); nothing)
f_kern()
@printf("RESULT kernel=jl_triad_kernel seconds=%.6f check=%.15e\n", best(f_kern, 5), Array(a)[m ÷ 2])

# matmul through CUBLAS (mul!), 1536 x 1536 Float32
using LinearAlgebra
p = CuArray(rand(Float32, 1536, 1536)); q = CuArray(rand(Float32, 1536, 1536)); r = similar(p)
f_mm() = (mul!(r, p, q); nothing)
f_mm()
@printf("RESULT kernel=jl_matmul seconds=%.6f check=%.6e\n", best(f_mm, 5), sum(Array(r)[1:61:end, 1]))
