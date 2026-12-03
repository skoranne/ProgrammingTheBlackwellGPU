# px07_jit_breakdown.jl : where the time of a first @cuda call goes.
# Every measurement uses a kernel that has not been compiled before in this
# process: the triad kernel is defined several times under different names.
t_load = @elapsed using CUDA
using Printf
const C = CUDA.CUDACore
const G = C.GPUCompiler
@printf("RESULT stage=using_CUDA seconds=%.4f\n", t_load)

t_ctx = @elapsed (CUDA.zeros(Float64, 16); CUDA.synchronize())
@printf("RESULT stage=first_array_and_context seconds=%.4f\n", t_ctx)

m = 1 << 24
a = CUDA.zeros(Float64, m); b = CUDA.fill(1.0, m); c = CUDA.fill(2.0, m)

for name in (:k1, :k2, :k3, :k4, :k5, :k6, :k7, :k8, :k9, :k10)
    @eval function $name(a, b, c, s)
        i = (blockIdx().x - 1) * blockDim().x + threadIdx().x
        if i <= length(a)
            @inbounds a[i] = b[i] + s * c[i]
        end
        return nothing
    end
end

# 1. whole compilation (no launch) of three fresh kernels, in order
for (i, f) in enumerate((k1, k2, k3))
    t = @elapsed @cuda launch=false f(a, b, c, 3.0)
    @printf("RESULT stage=cufunction_fresh_%d seconds=%.4f\n", i, t)
end
t = @elapsed @cuda launch=false k1(a, b, c, 3.0)
@printf("RESULT stage=cufunction_cached seconds=%.9f\n", t)
t = minimum(@elapsed(@cuda launch=false k1(a, b, c, 3.0)) for _ in 1:1000)
@printf("RESULT stage=cufunction_cached_best_of_1000 seconds=%.9f\n", t)

# 2. the stages, each on a fresh kernel
tt = Tuple{map(x -> typeof(cudaconvert(x)), (a, b, c, 3.0))...}
job_of(f) = G.CompilerJob(G.methodinstance(typeof(f), tt), C.compiler_config(device()))

function stages(f)
    job = job_of(f)
    t_ptx = @elapsed ptx = C.emit_ptx(job)               # inference, LLVM IR, optimisation, NVPTX
    t_asm = @elapsed image = C.assemble(job, ptx.asm, ptx.needs_cudadevrt)   # ptxas (a process)
    t_lnk = @elapsed fun = C.link_kernel(image, ptx.entry, ptx.relocations)  # cuModuleLoadData
    return t_ptx, t_asm, t_lnk, length(ptx.asm), length(image)
end
for f in (k4, k5)
    t_ptx, t_asm, t_lnk, nptx, ncubin = stages(f)
    @printf("RESULT stage=emit_ptx seconds=%.4f\n", t_ptx)
    @printf("RESULT stage=ptxas seconds=%.4f\n", t_asm)
    @printf("RESULT stage=module_load seconds=%.6f\n", t_lnk)
    @printf("RESULT ptx_bytes=%d cubin_bytes=%d\n", nptx, ncubin)
end

# 3. inside emit_ptx: Julia IR only, then up to LLVM IR
for f in (k6, k7)
    job = job_of(f)
    t_ty = @elapsed G.code_typed(job)
    t_ll = @elapsed G.JuliaContext() do ctx
        G.compile(:llvm, job)
    end
    @printf("RESULT stage=code_typed seconds=%.4f\n", t_ty)
    @printf("RESULT stage=typed_plus_llvm seconds=%.4f\n", t_ll)
end

# 4. compile, then the first and the second launch through the kernel object:
#    the first launch compiles host code (argument conversion, cudacall) for this kernel type
for f in (k9, k10)
    t_c = @elapsed kobj = @cuda launch=false f(a, b, c, 3.0)
    t_1 = @elapsed (kobj(a, b, c, 3.0; threads=256, blocks=cld(m, 256)); CUDA.synchronize())
    t_2 = @elapsed (kobj(a, b, c, 3.0; threads=256, blocks=cld(m, 256)); CUDA.synchronize())
    @printf("RESULT stage=compile_only seconds=%.4f first_launch=%.4f second_launch=%.6f\n", t_c, t_1, t_2)
end

# 5. what @time reports for a first call and a second call
print("first  call:"); CUDA.@sync @time @cuda threads=256 blocks=cld(m, 256) k8(a, b, c, 3.0)
print("second call:"); CUDA.@sync @time @cuda threads=256 blocks=cld(m, 256) k8(a, b, c, 3.0)

if length(ARGS) > 0   # the PTX text that is handed to ptxas
    write(ARGS[1], C.emit_ptx(job_of(k1)).asm)
end
