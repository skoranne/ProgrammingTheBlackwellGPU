# julia_pipeline.jl : every stage of CUDA.jl's compilation of one kernel,
# and what the just-in-time compilation costs.
using CUDA, InteractiveUtils, Printf

function triad_kernel!(a, b, c, s)
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if i <= length(a)
        @inbounds a[i] = b[i] + s * c[i]
    end
    return nothing
end

m = 1 << 24
a = CUDA.zeros(Float64, m); b = CUDA.fill(1.0, m); c = CUDA.fill(2.0, m)
outdir = length(ARGS) > 0 ? ARGS[1] : "."

# first call: Julia inference + LLVM + PTX + driver JIT
t_first = @elapsed CUDA.@sync @cuda threads=256 blocks=cld(m, 256) triad_kernel!(a, b, c, 3.0)
t_second = @elapsed CUDA.@sync @cuda threads=256 blocks=cld(m, 256) triad_kernel!(a, b, c, 3.0)
@printf("RESULT kernel=jl_first_call seconds=%.6f\n", t_first)
@printf("RESULT kernel=jl_second_call seconds=%.6f\n", t_second)

# compile once, launch many times
k = @cuda launch=false triad_kernel!(a, b, c, 3.0)
k(a, b, c, 3.0; threads=256, blocks=cld(m, 256)); CUDA.synchronize()
tl = minimum(@elapsed(begin
    for _ in 1:1000
        k(a, b, c, 3.0; threads=1, blocks=1)
    end
    CUDA.synchronize()
end) for _ in 1:3) / 1000
tm = minimum(@elapsed(begin
    for _ in 1:1000
        @cuda threads=1 blocks=1 triad_kernel!(a, b, c, 3.0)
    end
    CUDA.synchronize()
end) for _ in 1:3) / 1000
@printf("RESULT kernel=jl_launch_cached_object seconds=%.9f\n", tl)
@printf("RESULT kernel=jl_launch_macro seconds=%.9f\n", tm)

# a second element type forces a second specialisation
a32 = CUDA.zeros(Float32, m); b32 = CUDA.fill(1f0, m); c32 = CUDA.fill(2f0, m)
t_f32 = @elapsed CUDA.@sync @cuda threads=256 blocks=cld(m, 256) triad_kernel!(a32, b32, c32, 3f0)
@printf("RESULT kernel=jl_first_call_float32 seconds=%.6f\n", t_f32)

# broadcast: the kernel is generated from the expression
t_b1 = @elapsed CUDA.@sync (a .= b .+ 3.0 .* c)
t_b2 = @elapsed CUDA.@sync (a .= b .+ 3.0 .* c)
@printf("RESULT kernel=jl_broadcast_first seconds=%.6f\n", t_b1)
@printf("RESULT kernel=jl_broadcast_second seconds=%.6f\n", t_b2)

# the stages, written to files
dump(f, name) = open(f, joinpath(outdir, name), "w")
dump("jl_triad_lowered.txt") do io
    print(io, @code_lowered triad_kernel!(cudaconvert(a), cudaconvert(b), cudaconvert(c), 3.0))
end
typed = CUDA.@device_code_typed @cuda launch=false triad_kernel!(a, b, c, 3.0)
dump(io -> show(io, MIME"text/plain"(), typed), "jl_triad_typed.txt")
dump(io -> (CUDA.@device_code_llvm io=io debuginfo=:none @cuda launch=false triad_kernel!(a, b, c, 3.0)), "jl_triad_llvm.txt")
dump(io -> (CUDA.@device_code_llvm io=io debuginfo=:none optimize=false @cuda launch=false triad_kernel!(a, b, c, 3.0)), "jl_triad_llvm_unopt.txt")
for (name, f) in (("ptx", io -> (CUDA.@device_code_ptx io=io @cuda launch=false triad_kernel!(a, b, c, 3.0))),
                  ("sass", io -> (CUDA.@device_code_sass io=io @cuda launch=false triad_kernel!(a, b, c, 3.0))))
    try
        dump(f, "jl_triad_$name.txt")
    catch e
        println("stage $name not available: ", sprint(showerror, e)[1:min(end, 120)])
    end
end
dump(io -> (CUDA.@device_code_llvm io=io debuginfo=:none (a .= b .+ 3.0 .* c)), "jl_broadcast_llvm.txt")
