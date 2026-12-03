# px11_ccall.jl : Julia calls a CUDA C++ shared library on a CuArray.
# Build the library first (see px11_lib.cu), then: julia px11_ccall.jl
using CUDA, Printf
const lib = joinpath(@__DIR__, "libpx11.so")

n = 1 << 20
a = CUDA.ones(Float32, n)                 # device buffer owned by CUDA.jl
dp = pointer(a)                           # CuPtr{Float32}
ctx_jl = Ptr{Cvoid}(CUDA.context().handle)
ctx_c  = @ccall lib.px11_context()::Ptr{Cvoid}
@printf("device pointer        %s\n", string(dp))
@printf("context seen by Julia %s\ncontext seen by C     %s   same=%s\n",
        string(ctx_jl), string(ctx_c), string(ctx_jl == ctx_c))
@printf("pointer type reported by the CUDA runtime in the library: %d (2 = device)\n",
        @ccall lib.px11_pointer_type(dp::CuPtr{Cvoid})::Cint)

# a Julia kernel on the same buffer
function addone!(a)
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if i <= length(a)
        @inbounds a[i] += 1f0
    end
    return nothing
end
jl_kernel() = @cuda threads=256 blocks=cld(n, 256) addone!(a)
c_kernel(s, stream) = @ccall lib.px11_scale(dp::CuPtr{Cfloat}, n::Clong, s::Cfloat,
                                            stream::Ptr{Cvoid})::Cint

# x <- 2 (x + 1), twenty times: Julia kernel adds, C++ kernel doubles, no
# wait in between.  The result is right only if the 40 kernels ran in order.
function alternate!(stream)
    a .= 0f0
    CUDA.synchronize()
    for _ in 1:20
        jl_kernel()                      # on CUDA.jl's task-local stream
        c_kernel(2f0, stream)            # on the stream given to the library
    end
    CUDA.synchronize()
    @ccall lib.px11_sync()::Cint
    h = Array(a)
    return count(!=(2097150f0), h), h[1]
end
st = Ptr{Cvoid}(CUDA.stream().handle)
own = @ccall lib.px11_new_stream()::Ptr{Cvoid}
for (name, s) in (("Julia's stream", st), ("null stream", C_NULL), ("library's stream", own))
    for rep in 1:3
        wrong, v = alternate!(s)
        @printf("%-17s run %d: wrong=%d of %d  a[1]=%.1f (expected 2097150.0)\n", name, rep, wrong, n, v)
    end
end

# (3) cost of one launch through each path (kernel on 2^20 floats, with wait)
a .= 1f0
tc = minimum(CUDA.@elapsed(c_kernel(1f0, st)) for _ in 1:20)
tj = minimum(CUDA.@elapsed(jl_kernel()) for _ in 1:20)
@printf("RESULT kernel=jl_ccall_scale seconds=%.6f\n", tc)
@printf("RESULT kernel=jl_cuda_addone seconds=%.6f\n", tj)
# launch only, tiny problem: 10000 launches, then one wait
b = CUDA.ones(Float32, 256); bp = pointer(b)
k = @cuda launch=false addone!(b)
function many_c(bp, st, m)
    for _ in 1:m
        @ccall lib.px11_scale(bp::CuPtr{Cfloat}, 256::Clong, 1f0::Cfloat, st::Ptr{Cvoid})::Cint
    end
end
many_jl(k, b, m) = for _ in 1:m; k(b; threads=256, blocks=1); end
many_c(bp, st, 10); many_jl(k, b, 10); CUDA.synchronize()
tc = typemax(Int); tj = typemax(Int)
for _ in 1:5
    global tc, tj
    t0 = time_ns(); many_c(bp, st, 10000); t1 = time_ns(); CUDA.synchronize()
    t2 = time_ns(); many_jl(k, b, 10000); t3 = time_ns(); CUDA.synchronize()
    tc = min(tc, t1 - t0); tj = min(tj, t3 - t2)
end
@printf("launch cost: ccall into the library %.2f us, Julia kernel object %.2f us\n",
        tc / 1e4 / 1e3, tj / 1e4 / 1e3)
@printf("check b[1] = %.1f (expected 50011)\n", Array(b)[1])
