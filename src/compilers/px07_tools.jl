# px07_tools.jl : the inspection and timing tools of CUDA.jl on the triad,
# the kernels behind broadcast and mapreduce, and the cubin of the triad kernel.
using CUDA, Printf
const C = CUDA.CUDACore
const G = C.GPUCompiler
outdir = length(ARGS) > 0 ? ARGS[1] : "."

function triad_kernel!(a, b, c, s)
    i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
    if i <= length(a)
        @inbounds a[i] = b[i] + s * c[i]
    end
    return nothing
end
function k_alloc(a, b, c)          # the literal 3.0 and a two-element array
    i = threadIdx().x
    t = [b[i], c[i]]
    @inbounds a[i] = t[1] + 3.0 * t[2]
    return nothing
end

m = 1 << 24
a = CUDA.zeros(Float64, m); b = CUDA.fill(1.0, m); c = CUDA.fill(2.0, m)

# 1. which kernels does an array expression compile?
names(d) = sort([string(k.source.def.name) for k in keys(d)])
d = CUDA.@device_code_typed (a .= b .+ 3.0 .* c)
println("KERNELS broadcast: ", names(d))
n = 1 << 26; h = 1.0 / n
x = CUDA.zeros(Float64, n); x .= (CuArray(Float64.(0:n-1)) .+ 0.5) .* h
f_pi() = mapreduce(v -> 4.0 / (1.0 + v * v), +, x) * h
d = CUDA.@device_code_typed f_pi()
println("KERNELS mapreduce: ", names(d))
for k in keys(d)
    println("  ", k.source.def.name, " : ", length(k.source.specTypes.parameters) - 1, " arguments")
end
t1 = CUDA.@elapsed f_pi()
t2 = minimum(CUDA.@elapsed(f_pi()) for _ in 1:5)
@printf("RESULT kernel=jl_pi first_after_compile=%.6f best_of_5=%.6f value=%.15f\n", t1, t2, f_pi())

# 2. timing with and without synchronization
f_triad() = (a .= b .+ 3.0 .* c; nothing)
f_triad(); CUDA.synchronize()
t_nosync = minimum(@elapsed(f_triad()) for _ in 1:5); CUDA.synchronize()
t_sync   = minimum(@elapsed(CUDA.@sync f_triad()) for _ in 1:5)
t_cuda   = minimum(CUDA.@elapsed(f_triad()) for _ in 1:5)
@printf("RESULT triad_broadcast elapsed_no_sync=%.9f elapsed_sync=%.6f CUDA_elapsed=%.6f\n", t_nosync, t_sync, t_cuda)
print("Base.@time (no sync): "); @time f_triad()
CUDA.synchronize()
print("CUDA.@time:           "); CUDA.@time f_triad()

# 3. the profiler
println("---- CUDA.@profile")
show(stdout, MIME"text/plain"(), CUDA.@profile begin
    for _ in 1:20
        f_triad()
    end
    @cuda threads=256 blocks=cld(m, 256) triad_kernel!(a, b, c, 3.0)
end)
println()

# 4. reflection that returns nothing useful on this installation
buf = IOBuffer(); CUDA.@device_code_sass io=buf @cuda launch=false triad_kernel!(a, b, c, 3.0)
println("device_code_sass bytes: ", position(buf))
println("device_code_native defined: ", isdefined(CUDA, Symbol("@device_code_native")))
println("---- @device_code_warntype of k_global is in px07_warntype.txt")

# 5. the cubin that ptxas returns for the triad kernel, and LLVM IR of k_alloc
tt = Tuple{map(x -> typeof(cudaconvert(x)), (a, b, c, 3.0))...}
job = G.CompilerJob(G.methodinstance(typeof(triad_kernel!), tt), C.compiler_config(device()))
ptx = C.emit_ptx(job)
write(joinpath(outdir, "px07_triad.cubin"), C.assemble(job, ptx.asm, ptx.needs_cudadevrt))
open(joinpath(outdir, "px07_alloc_llvm.txt"), "w") do io
    CUDA.@device_code_llvm io=io debuginfo=:none @cuda launch=false k_alloc(a, b, c)
end
scale = 3.0
function k_global(a, b, c)
    i = threadIdx().x
    @inbounds a[i] = b[i] + scale * c[i]
    return nothing
end
open(joinpath(outdir, "px07_warntype.txt"), "w") do io
    try
        CUDA.@device_code_warntype io=io @cuda launch=false k_global(a, b, c)
    catch
    end
end
